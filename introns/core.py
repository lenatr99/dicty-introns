"""Counting rules shared by every library: read filters, gene assignment and unit classes."""

import gzip
from collections import defaultdict
from functools import lru_cache

import pysam
from .config import AX4_ATLAS, CELLRANGER_GTF, GENE_TABLE, REF3_GTF
from .gtf import attributes, complement, merge_intervals, read_mapping
from .io import read_tsv



REFERENCE_OPS = {0, 2, 3, 7, 8}  # M, D, N, =, X consume reference positions


def splice_skips(read):
    """N-gaps of one alignment, walking the CIGAR once."""
    skips, position = [], read.reference_start
    for operation, length in read.cigartuples or []:
        if operation == 3:
            skips.append((position, position + length))
        if operation in REFERENCE_OPS:
            position += length
    return skips


def aligned_blocks_and_skips(read):
    """Aligned blocks and N-gaps. Blocks are not merged: an insertion or deletion ends a block,
    as in the snapTotal and AX4 boundary rule. (gtf.merge_intervals is for 1-based closed
    intervals and would join half-open blocks across 1-base deletions and insertions.)"""
    return list(read.get_blocks()), splice_skips(read)


def encode_umi(umi: str) -> int | None:
    value = 0
    for base in umi:
        bits = {"A": 0, "C": 1, "G": 2, "T": 3}.get(base)
        if bits is None:
            return None
        value = (value << 2) | bits
    return value


SNAP_PRIMER = 'AGGAGAGTGTGAGTGATGGTTGAGGATGTGTGGAG'


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def read_valid_umis(path, wanted, barcode, primer=SNAP_PRIMER, max_barcode_mismatches=1, max_primer_mismatches=3):
    """snapTotal read 2: 8-base cell barcode, 35-base primer, 5-base UMI."""
    umis, qc = {}, defaultdict(int)
    with pysam.FastxFile(str(path)) as fastq:
        for read in fastq:
            qc['read2_records'] += 1
            if read.name not in wanted:
                continue
            qc['wanted_read2_records'] += 1
            sequence = read.sequence.upper()
            if len(sequence) < 48:
                qc['rejected_short_read2'] += 1
                continue
            if hamming(sequence[:8], barcode) > max_barcode_mismatches:
                qc['rejected_cell_barcode'] += 1
                continue
            if hamming(sequence[8:43], primer) > max_primer_mismatches:
                qc['rejected_primer'] += 1
                continue
            umi = sequence[43:48]
            if len(umi) != 5 or any(base not in 'ACGT' for base in umi):
                qc['rejected_umi'] += 1
                continue
            umis[read.name] = umi
            qc['valid_read2_umi'] += 1
    return umis, dict(sorted(qc.items()))


EMPTY = (0, 0, 0, 0, 0, 0)


def combine(a, b):
    return tuple(x | y for x, y in zip(a, b))


def classify(state):
    intron, _, _, splice, ambiguous, exon = state
    if ambiguous:
        return 'excluded_ambiguous'
    if intron & splice:
        return 'excluded_conflict'
    if intron:
        return 'intron'
    if exon:
        return 'exon'
    raise ValueError('Gene-assigned unit has no aligned exon or intron bases')


def set_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def unique_primary(read):
    return (not (read.is_unmapped or read.is_secondary or read.is_supplementary
                 or read.is_qcfail)
            and read.mapping_quality == 255
            and read.has_tag('NH') and read.get_tag('NH') == 1)


def eligible_genes():
    return {r['gene_id'] for r in read_tsv(GENE_TABLE) if r['structural_status'] == 'eligible_pending_expression'}


class Annotation:
    def __init__(self, models, eligible):
        self.models = models
        self.eligible = set(eligible)
        self.bins = defaultdict(set)
        self.exons, self.introns = {}, {}
        self.catalog = []
        for gene, m in models.items():
            for bucket in range((m['start'] - 1) // 1024, (m['end'] - 1) // 1024 + 1):
                self.bins[m['chrom'], bucket].add(gene)
            if gene not in self.eligible:
                continue
            exons = merge_intervals(m['exons'])
            self.exons[gene] = [(a - 1, b) for a, b in exons]
            self.introns[gene] = [(a - 1, b) for a, b in complement(m['start'], m['end'], exons)]
            for ordinal, (a, b) in enumerate(self.introns[gene]):
                self.catalog.append(dict(intron_id=f'{gene}|{m["chrom"]}:{a+1}-{b}:{m["strand"]}',
                                         gene_id=gene, ordinal=ordinal, chrom=m['chrom'],
                                         start=a+1, end=b, length_bp=b-a))

    @classmethod
    def load(cls):
        eligible = eligible_genes()
        ids = set()
        with gzip.open(CELLRANGER_GTF, 'rt') as handle:
            for line in handle:
                if line.strip() and not line.startswith('#'):
                    ids.add(attributes(line.rstrip().split('\t')[8])['gene_id'])
        models = read_mapping(CELLRANGER_GTF, ids)
        ref3 = read_mapping(REF3_GTF, eligible)
        assert all(models[g] == ref3[g] for g in eligible), 'Shared gene structures differ'
        return cls(models, eligible)

    def evidence(self, read):
        blocks, skips = aligned_blocks_and_skips(read)
        return self.geometry(read.reference_name, tuple(blocks), tuple(skips))

    @lru_cache(maxsize=50000)
    def geometry(self, chrom, blocks, skips):
        candidates = set()
        for a, b in blocks:
            for bucket in range(a // 1024, (b - 1) // 1024 + 1):
                for gene in self.bins.get((chrom, bucket), ()):
                    m = self.models[gene]
                    if a < m['end'] and b > m['start'] - 1:
                        candidates.add(gene)
        result = []
        for gene in sorted(candidates & self.eligible):
            intron = boundary5 = boundary10 = splice = 0
            exons = self.exons[gene]
            for j, (left, right) in enumerate(self.introns[gene]):
                bit = 1 << j
                if any(a < right and b > left for a, b in skips):
                    splice |= bit
                for a, b in blocks:
                    inside = max(0, min(b, right) - max(a, left))
                    if not inside:
                        continue
                    intron |= bit
                    anchor = 0
                    if a < left < b:
                        anchor = max(anchor, min(inside, left - max(a, exons[j][0])))
                    if a < right < b:
                        anchor = max(anchor, min(inside, min(b, exons[j+1][1]) - right))
                    if anchor >= 5:
                        boundary5 |= bit
                    if anchor >= 10:
                        boundary10 |= bit
            exon = int(any(a < y and b > x for a, b in blocks for x, y in exons))
            result.append((gene, (intron, boundary5, boundary10, splice,
                                  int(len(candidates) > 1), exon)))
        return frozenset(candidates), tuple(result)


def original_annotation():
    eligible = eligible_genes()
    return Annotation(read_mapping(CELLRANGER_GTF, eligible), eligible)


def fragment_evidence(evidence):
    """Union both mates before gene assignment; no pair counted once per intron."""
    candidates, states = set(), {}
    for genes, rows in evidence:
        candidates.update(genes)
        for gene, state in rows:
            states[gene] = combine(states.get(gene, EMPTY), state)
    if len(candidates) > 1:
        states = {g: combine(s, (0, 0, 0, 0, 1, 0)) for g, s in states.items()}
    return states


def atlas_barcode(name):
    """10x barcode (as in the BAM CB tag) from an atlas cell name.

    The merged atlas made names unique across time points by appending '-1', '-2', ...
    to repeated barcodes (e.g. 'ACGT...-1-1'); the BAM keeps the original 'ACGT...-1'.
    """
    parts = name.split('-')
    assert len(parts) >= 2 and parts[1] == '1', f'Unexpected atlas cell name: {name}'
    return f'{parts[0]}-1'


def atlas_cells():
    """Cell name, collection time and reporter tag of every cell in the AX4 atlas."""
    with gzip.open(AX4_ATLAS, 'rt') as handle:
        rows = [line.rstrip('\n').split('\t') for line in handle][1:]
    return rows


def poly_cells(hour):
    """Poly(A) cells at one time point: every cell of the published AX4 atlas."""
    cells = [atlas_barcode(name) for name, time, _ in atlas_cells() if time == f'{hour}hr']
    assert cells and len(set(cells)) == len(cells), f'No or duplicate atlas cells at {hour} h'
    return cells
