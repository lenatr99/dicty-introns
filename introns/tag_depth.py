"""Intron- and gene-length ratios of each tagged poly(A) culture at one exon depth at 0 h and 16 h.

Each culture is subsampled five times to the exon depth of the snapTotal-seq 16 h pool, and the
median of the five subsets is its value. Antisense-overlapping genes are not removed here.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import subsets, summarize
from .config import HARMONIZED_JUNCTIONS, HARMONIZED_TIMECOURSE, POLY_REPLICATES, TAG_DEPTH
from .core import original_annotation
from .io import read_json
from .replicate_lengths import read_counts
from .replicates import TAGS

HOURS = ('00', '16')
DRAWS = 5
SEED = 20260928
METRICS = ('intronic_fraction', 'boundary10', 'gene_span')


def hour_draws(hour, annotation, target, keep=None):
    dirs = [HARMONIZED_JUNCTIONS / f'poly_{hour}_chr{c}' for c in range(1, 7)]
    cells = pd.read_csv(POLY_REPLICATES / f'poly_{hour}_cells.tsv', sep='\t')
    subsets.check_cell_tables(dirs, cells)
    cell_exon = subsets.exon_totals(dirs, len(cells))
    genes, introns = summarize.combine_tables(*map(list, zip(*(read_counts(d) for d in dirs))))
    rng = np.random.default_rng(SEED + int(hour))
    selections, records = [], []
    for tag in TAGS:
        ids = cells.loc[cells.tag.eq(tag), 'cell'].to_numpy()
        if int(cell_exon[ids].sum()) < target:
            raise ValueError(f'{tag} at {hour} h has fewer exon reads than the target')
        for draw in range(DRAWS):
            chosen, achieved = subsets.draw_subset(cell_exon, target, rng, ids)
            selections.append(chosen)
            records.append(dict(hour=hour, unit=tag, draw=draw, cells=int(chosen.sum()), exon=achieved))
    for record, g, i in zip(records, *subsets.aggregate_subsets(dirs, selections, genes, introns)):
        if keep is not None:
            g = g.loc[keep]
        comparisons, _ = summarize.comparisons(g, i, annotation, True)
        assert all(comparisons[c]['matching_gate'] == 'PASS' for c in METRICS[1:]), record
        record.update(intronic_fraction=summarize.abundance(g)['intronic_fraction'],
                      boundary10=comparisons['boundary10']['ratio'], gene_span=comparisons['gene_span']['ratio'])
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=TAG_DEPTH)
    args = ap.parse_args()
    target = read_json(HARMONIZED_TIMECOURSE / 'summary/summary.json')['poly']['exon_target']
    annotation = original_annotation()
    draws = pd.DataFrame([r for h in HOURS for r in hour_draws(h, annotation, target)])
    tags = draws.groupby(['hour', 'unit'], sort=False)[['cells', 'exon', *METRICS]].median().reset_index()
    args.output.mkdir(parents=True, exist_ok=True)
    draws.to_csv(args.output / 'draws.tsv', sep='\t', index=False)
    tags.to_csv(args.output / 'tags.tsv', sep='\t', index=False)
    print(tags.to_string(index=False))


if __name__ == '__main__':
    main()
