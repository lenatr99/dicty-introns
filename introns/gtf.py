"""GTF parsing and gene-structure measures."""

import gzip
import re
from statistics import median


ATTR_RE = re.compile(r'(\S+) "([^"]*)"')


PRIMARY_CHROMS = {f'chr{i}' for i in range(1, 7)}


def attributes(text):
    return dict(ATTR_RE.findall(text))


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(set(intervals)):
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(start, end) for start, end in merged]


def complement(start, end, covered):
    gaps = []
    cursor = start
    for left, right in covered:
        if left > cursor:
            gaps.append((cursor, left - 1))
        cursor = max(cursor, right + 1)
    if cursor <= end:
        gaps.append((cursor, end))
    return gaps


def read_mapping(path, gene_ids):
    """Gene models (contig, strand, bounds, exons, transcripts) for the wanted IDs; plain or gzip GTF."""
    models = {}
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 9:
                raise ValueError('Malformed mapping GTF record')
            attrs = attributes(fields[8])
            gene = attrs.get('gene_id')
            if gene not in gene_ids:
                continue
            chrom, strand = fields[0], fields[6]
            start, end = int(fields[3]), int(fields[4])
            if start < 1 or end < start:
                raise ValueError(f'Invalid GTF coordinates: {gene}')
            model = models.setdefault(gene, dict(chrom=chrom, strand=strand,
                                      start=start, end=end, exons=[], transcripts=set()))
            if (chrom, strand) != (model['chrom'], model['strand']):
                raise ValueError(f'Conflicting contig/strand: {gene}')
            model['start'] = min(model['start'], start)
            model['end'] = max(model['end'], end)
            if 'transcript_id' in attrs:
                model['transcripts'].add(attrs['transcript_id'])
            if fields[2] == 'exon':
                model['exons'].append((start, end))
    return models


def mapping_metrics(model):
    """Lengths and a structural-eligibility status for one gene model."""
    exons = merge_intervals(model['exons'])
    gaps = complement(model['start'], model['end'], exons) if exons else []
    lengths = [end - start + 1 for start, end in gaps]
    terminal = bool(exons) and (exons[0][0] > model['start'] or exons[-1][1] < model['end'])
    metrics = dict(chrom=model['chrom'], strand=model['strand'],
                   gene_start=model['start'], gene_end=model['end'],
                   gene_span_bp=model['end'] - model['start'] + 1,
                   union_exon_bp=sum(b - a + 1 for a, b in exons),
                   intron_count=len(gaps), total_intron_bp=sum(lengths),
                   max_intron_bp=max(lengths, default=0),
                   median_intron_bp=median(lengths) if lengths else '',
                   transcript_count=len(model['transcripts']), terminal_gap=int(terminal))
    if not exons:
        status = 'no_exons'
        for key in ('intron_count', 'total_intron_bp', 'max_intron_bp'):
            metrics[key] = ''  # Unavailable annotation is not evidence of zero introns.
    elif terminal:
        status = 'terminal_uncovered_region'
    elif len(model['transcripts']) != 1:
        status = 'not_single_transcript'
    elif model['chrom'] not in PRIMARY_CHROMS:
        status = 'nonprimary_contig'
    elif not gaps:
        status = 'intronless'
    else:
        status = 'eligible_pending_expression'
    metrics['structural_status'] = status
    return metrics
