"""Count exon and intron units in one library (snapTotal-seq cell, poly(A) chromosome shard or bulk library)."""

import argparse
import csv
import gzip
import heapq
import json
from collections import Counter
from collections import defaultdict
from pathlib import Path

import pysam

from . import core
from . import gtf
from .config import AX4_ATLAS, CELLRANGER_GTF, GENE_TABLE, REF3_GTF
from .core import Annotation, EMPTY, classify, combine, encode_umi, fragment_evidence, read_valid_umis, set_bits, unique_primary
from .io import new_output, sha256, utc_now, write_json, write_tsv


LABELS = ('exon', 'intron', 'excluded_ambiguous', 'excluded_conflict')


INTRON_FIELDS = ('any_intron', 'boundary5', 'boundary10', 'excluded_intron')


def fingerprint(path):
    s = path.stat()
    return dict(path=str(path.resolve()), size=s.st_size, mtime_ns=s.st_mtime_ns)


class Counts:
    def __init__(self, annotation, output):
        self.annotation = annotation
        self.genes, self.introns = defaultdict(Counter), defaultdict(Counter)
        self.gcells, self.icells = defaultdict(lambda: defaultdict(set)), defaultdict(lambda: defaultdict(set))
        self.handles = [gzip.open(output / name, 'wt') for name in ('gene_cells.tsv.gz', 'intron_cells.tsv.gz')]
        self.gwriter, self.iwriter = [csv.writer(h, delimiter='\t', lineterminator='\n') for h in self.handles]
        self.gwriter.writerow(['gene_id', 'cell', *LABELS])
        self.iwriter.writerow(['gene_id', 'ordinal', 'cell', *INTRON_FIELDS])
        self.qc = Counter()

    def consume(self, gene, molecules):
        by_cell, intron_cell = defaultdict(Counter), defaultdict(Counter)
        for (cell, _), state in molecules.items():
            label = classify(state)
            self.qc[label + '_gene_units'] += 1
            self.genes[gene][label] += 1
            self.gcells[gene][label].add(cell)
            by_cell[cell][label] += 1
            for j in set_bits(state[0]):
                key = (gene, j)
                self.introns[key]['any_intron'] += 1
                self.icells[key]['any_intron'].add(cell)
                intron_cell[j, cell]['any_intron'] += 1
                fields = (['excluded_intron'] if label.startswith('excluded') else
                          [f'boundary{anchor}' for anchor, mask in ((5, state[1]), (10, state[2]))
                           if mask & (1 << j)])
                for field in fields:
                    self.introns[key][field] += 1
                    self.icells[key][field].add(cell)
                    intron_cell[j, cell][field] += 1
        for cell, counts in sorted(by_cell.items()):
            self.gwriter.writerow([gene, cell, *[counts[f] for f in LABELS]])
        for (j, cell), counts in sorted(intron_cell.items()):
            self.iwriter.writerow([gene, j, cell, *[counts[f] for f in INTRON_FIELDS]])

    def finish(self, output):
        for handle in self.handles:
            handle.close()
        grows, irows = [], []
        for gene in sorted(self.annotation.eligible):
            row = dict(gene_id=gene)
            for field in LABELS:
                row[field] = self.genes[gene][field]
                row[field + '_cells'] = len(self.gcells[gene][field])
            grows.append(row)
        for intron in self.annotation.catalog:
            key = (intron['gene_id'], intron['ordinal'])
            row = dict(intron)
            for field in INTRON_FIELDS:
                row[field] = self.introns[key][field]
                row[field + '_cells'] = len(self.icells[key][field])
            assert row['boundary10'] <= row['boundary5'] <= row['any_intron']
            assert row['boundary5'] + row['excluded_intron'] <= row['any_intron']
            irows.append(row)
        for field in LABELS:
            assert sum(r[field] for r in grows) == self.qc[field + '_gene_units']
        write_tsv(output / 'genes.tsv', grows[0], grows)
        write_tsv(output / 'introns.tsv', irows[0], irows)


def count_sc(args, annotation, counts, qc):
    umis = None
    if args.dataset == 'snap':
        with pysam.AlignmentFile(args.bam) as bam:
            wanted = {r.query_name for r in bam.fetch(until_eof=True) if unique_primary(r)}
        umis, read2qc = read_valid_umis(args.read2, wanted, args.sample.rsplit('_', 1)[-1])
        qc.update(read2qc)
        del wanted
        cells = {args.sample: 0}
    else:
        cells = {c: i for i, c in enumerate(core.poly_cells(args.hour))}
    qc['retained_cells'] = len(cells)
    active, heap = {}, []
    chrom = None
    last = (-1, -1)

    def flush(gene):
        counts.consume(gene, active.pop(gene))

    with pysam.AlignmentFile(args.bam, threads=2, index_filename=args.index) as bam:
        assert bam.header.to_dict().get('HD', {}).get('SO') == 'coordinate'
        iterator = bam.fetch(args.chrom) if args.chrom else bam.fetch(until_eof=True)
        for read in iterator:
            qc['alignment_records'] += 1
            if qc['alignment_records'] % 5_000_000 == 0:
                print(f'{utc_now()} {args.sample}: {qc["alignment_records"]:,} records', flush=True)
            if read.is_unmapped:
                qc['unmapped_records'] += 1
                continue
            position = (read.reference_id, read.reference_start)
            assert position >= last, 'BAM out of coordinate order'
            last = position
            if chrom != read.reference_name:
                for gene in list(active):
                    flush(gene)
                heap.clear()
                chrom = read.reference_name
            while heap and heap[0][0] <= read.reference_start:
                _, gene = heapq.heappop(heap)
                flush(gene)
            if not unique_primary(read):
                qc['excluded_alignment_quality'] += 1
                continue
            if umis is not None:
                cell, umi = args.sample, umis.get(read.query_name)
            else:
                cell = read.get_tag('CB') if read.has_tag('CB') else None
                umi = read.get_tag('UB') if read.has_tag('UB') else None
            if cell not in cells:
                qc['excluded_cell'] += 1
                continue
            encoded = encode_umi(umi) if umi else None
            if encoded is None:
                qc['excluded_umi'] += 1
                continue
            _, evidence = annotation.evidence(read)
            if not evidence:
                qc['no_eligible_gene_records'] += 1
            for gene, state in evidence:
                if gene not in active:
                    active[gene] = {}
                    heapq.heappush(heap, (annotation.models[gene]['end'], gene))
                # Include length so integer encoding cannot conflate different UMI lengths.
                key = (cells[cell], (len(umi), encoded))
                active[gene][key] = combine(active[gene].get(key, EMPTY), state)
        for gene in list(active):
            flush(gene)
    write_tsv(args.output / 'cells.tsv', ['cell', 'barcode'],
              [dict(cell=i, barcode=c) for c, i in cells.items()])


def count_bulk(args, annotation, counts, qc):
    pending = {}
    # Aggregate fragments per gene before writing cell tables, avoiding repeated
    # rows per library. No UMI deduplication: each query name is a fragment.
    gene_counts, intron_counts = defaultdict(Counter), defaultdict(Counter)

    def consume(parts):
        qc['fragments_seen'] += 1
        if not all(part[0] for part in parts):
            qc['excluded_fragment_quality'] += 1
            return
        states = fragment_evidence([part[1] for part in parts])
        if not states:
            qc['no_eligible_gene_fragments'] += 1
        for gene, state in states.items():
            label = classify(state)
            gene_counts[gene][label] += 1
            for j in set_bits(state[0]):
                values = intron_counts[gene, j]
                values['any_intron'] += 1
                if label.startswith('excluded'):
                    values['excluded_intron'] += 1
                else:
                    for field, mask in (('boundary5', state[1]), ('boundary10', state[2])):
                        values[field] += bool(mask & (1 << j))

    with pysam.AlignmentFile(args.bam, threads=2) as bam:
        for read in bam.fetch(until_eof=True):
            qc['alignment_records'] += 1
            if qc['alignment_records'] % 5_000_000 == 0:
                print(f'{utc_now()} {args.sample}: {qc["alignment_records"]:,} records', flush=True)
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            good = unique_primary(read)
            part = (good, annotation.evidence(read) if good else None)
            if not read.is_paired or read.mate_is_unmapped:
                consume([part])
            elif read.query_name in pending:
                previous, mate1 = pending.pop(read.query_name)
                assert mate1 != read.is_read1, 'Repeated primary mate'
                consume([previous, part])
            else:
                pending[read.query_name] = (part, read.is_read1)
        qc['excluded_missing_mate'] = len(pending)
    for gene, values in gene_counts.items():
        counts.genes[gene].update(values)
        for field in LABELS:
            counts.qc[field + '_gene_units'] += values[field]
            if values[field]:
                counts.gcells[gene][field].add(0)
        counts.gwriter.writerow([gene, 0, *[values[f] for f in LABELS]])
    for (gene, j), values in intron_counts.items():
        counts.introns[gene, j].update(values)
        for field in INTRON_FIELDS:
            if values[field]:
                counts.icells[gene, j][field].add(0)
        counts.iwriter.writerow([gene, j, 0, *[values[f] for f in INTRON_FIELDS]])
    write_tsv(args.output / 'cells.tsv', ['cell', 'barcode'], [dict(cell=0, barcode=args.sample)])


def run(args):
    new_output(args.output)
    pysam.quickcheck(str(args.bam))
    annotation = Annotation.load()
    args.output.mkdir(parents=True)
    sources = [Path(__file__), Path(core.__file__), Path(gtf.__file__), CELLRANGER_GTF, REF3_GTF, GENE_TABLE]
    if args.dataset == 'poly':
        sources.append(AX4_ATLAS)
    inputs = [args.bam] + ([args.read2] if args.read2 else []) + ([args.index] if args.index else [])
    meta = dict(started=utc_now(), dataset=args.dataset, hour=args.hour, sample=args.sample,
                policy_version=1, chrom=args.chrom, eligible_genes=len(annotation.eligible),
                source_sha256={str(x): sha256(x) for x in sources},
                input_files=[fingerprint(x) for x in inputs],
                counting_unit='paired fragment' if args.dataset == 'bulk' else 'cell/gene/UMI',
                gene_assignment='Unstranded aligned-block overlap; all annotated genes compete.',
                abundance='I/(I+E); any intronic aligned base, including boundary; each gene unit once.',
                exclusions='Ambiguous gene or intronic and splice-skip evidence at the same intron.',
                boundary='Same uninterrupted block with >=5 or >=10 bp exon AND intron anchors.',
                control='No intronic aligned evidence, including weak or excluded evidence, at target.')
    write_json(args.output / 'RUN_METADATA.json', meta)
    qc = Counter()
    counts = Counts(annotation, args.output)
    print(f'{utc_now()} START {args.dataset} {args.hour} {args.sample}', flush=True)
    (count_bulk if args.dataset == 'bulk' else count_sc)(args, annotation, counts, qc)
    counts.finish(args.output)
    qc.update(counts.qc)
    assert [fingerprint(x) for x in inputs] == meta['input_files'], 'Input changed during counting'
    write_json(args.output / 'COMPLETE.json', dict(status='PASS', finished=utc_now(), qc=dict(qc),
               output_sha256={x.name: sha256(x) for x in args.output.iterdir() if x.is_file()}))
    print(f'{utc_now()} COMPLETE {args.sample} {json.dumps(dict(qc))}', flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset', choices=('snap', 'poly', 'bulk'), required=True)
    p.add_argument('--hour', choices=('00', '16'), required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--bam', type=Path, required=True)
    p.add_argument('--read2', type=Path)
    p.add_argument('--chrom', help='Independent chromosome shard (poly(A) only).')
    p.add_argument('--index', type=Path, help='Fresh index for chromosome sharding.')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if args.chrom:
        assert args.dataset == 'poly' and args.index is not None
    run(args)


if __name__ == '__main__':
    main()
