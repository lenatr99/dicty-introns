"""Gene table: protein-coding genes of reference 7 with their structure in dd_chrFL_2024.

A gene is eligible if its model has one transcript on chromosomes 1-6, at least one intron
and no uncovered terminal region (gtf.mapping_metrics).
"""

import argparse
import gzip
from collections import Counter
from pathlib import Path
from .config import GENE_TABLE, REF3_GTF, REF7_GTF
from .gtf import attributes, mapping_metrics, read_mapping
from .io import write_tsv



def coding_genes(gtf):
    genes = {}
    with gzip.open(gtf, 'rt') as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(fields) != 9 or fields[2] != 'gene':
                continue
            a = attributes(fields[8])
            if a.get('gene_biotype') == 'protein_coding':
                genes[a['gene_id']] = a.get('gene_name', a['gene_id'])
    return genes


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=GENE_TABLE)
    args = ap.parse_args()
    genes = coding_genes(REF7_GTF)
    models = read_mapping(REF3_GTF, set(genes))
    rows = []
    for gid in sorted(genes):
        model = models.get(gid)
        if model and model['chrom'] in {'chrFL', 'chrP4FL'}:
            continue
        row = dict(gene_id=gid, gene_name=genes[gid])
        row.update(mapping_metrics(model) if model else dict(structural_status='absent_mapping_gtf'))
        rows.append(row)
    columns = ['gene_id', 'gene_name', *mapping_metrics(next(iter(models.values())))]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output, columns, rows, mode='w')
    print(dict(Counter(r['structural_status'] for r in rows)))


if __name__ == '__main__':
    main()
