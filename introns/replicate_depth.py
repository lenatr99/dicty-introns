"""Each poly(A) tagged replicate subsampled to the snapTotal-seq exon depth."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from .config import HARMONIZED_JUNCTIONS, HARMONIZED_RUN, POLY_REPLICATES
from .core import Annotation
from .io import completed_inputs, new_output, read_json, runtime_record, sha256, utc_now, write_json
from .replicates import TAGS
from .subsets import aggregate_subsets, check_cell_tables, draw_subset, exon_totals
from .summarize import abundance, comparisons



RUN = HARMONIZED_RUN


SOURCE = HARMONIZED_JUNCTIONS


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=POLY_REPLICATES / 'depth')
    p.add_argument('--draws', type=int, default=5)
    args = p.parse_args()
    if args.draws < 1:
        p.error("--draws must be positive")
    assert read_json(POLY_REPLICATES / 'COMPLETE.json')['status'] == 'PASS'
    summary = read_json(RUN / 'summary/summary.json')
    new_output(args.output)
    args.output.mkdir(parents=True)
    annotation = Annotation.load()
    results = dict(started=utc_now(), description=__doc__, seed=20260928, draws=args.draws, tags=TAGS, hours={},
                   summary_sha256=sha256(RUN / 'summary/summary.json'),
                   replicates_sha256=sha256(POLY_REPLICATES / 'summary.json'), code_sha256=sha256(Path(__file__)))
    inputs = completed_inputs(RUN / 'summary')
    inputs.update(completed_inputs(POLY_REPLICATES, ['summary.json', 'poly_00_cells.tsv', 'poly_16_cells.tsv']))
    for hour in ('00', '16'):
        directories = [SOURCE / f'poly_{hour}_chr{c}' for c in range(1, 7)]
        for directory in directories:
            inputs.update(completed_inputs(directory, ['cells.tsv', 'gene_cells.tsv.gz', 'intron_cells.tsv.gz']))
        cells = pd.read_csv(POLY_REPLICATES / f'poly_{hour}_cells.tsv', sep='\t')
        assert np.array_equal(cells.cell, np.arange(len(cells)))
        check_cell_tables(directories, cells)
        cell_exon = exon_totals(directories, len(cells))
        assert int(cell_exon.sum()) == summary['cohorts'][f'poly_{hour}']['abundance']['exon']
        target = summary['cohorts'][f'snap_{hour}']['abundance']['exon']
        rng = np.random.default_rng(results['seed'] + int(hour))
        selections, draws = [], []
        for tag in TAGS:
            ids = np.flatnonzero(cells.tag.eq(tag).to_numpy())
            available = int(cell_exon[ids].sum())
            assert available > target, (hour, tag, available, target)
            for draw in range(args.draws):
                selected, achieved = draw_subset(cell_exon, target, rng, ids)
                n = int(selected.sum())
                selections.append(selected)
                draws.append(dict(tag=tag, draw=draw, cells=n, tag_cells=len(ids), exon_target=target,
                                  exon_achieved=achieved))
        gtemplate = pd.read_csv(RUN / f'summary/poly_{hour}_genes.tsv', sep='\t').set_index('gene_id')
        itemplate = pd.read_csv(RUN / f'summary/poly_{hour}_introns.tsv', sep='\t').set_index('intron_id')
        gdraws, idraws = aggregate_subsets(directories, selections, gtemplate, itemplate)
        for draw, genes, introns in zip(draws, gdraws, idraws):
            assert int(genes.exon.sum()) == draw['exon_achieved']
            stats, _ = comparisons(genes, introns, annotation, True)
            draw.update(abundance=abundance(genes), comparisons=stats)
            print(utc_now(), hour, draw['tag'], draw['draw'], draw['cells'],
                  round(stats['boundary10']['ratio'], 3), round(stats['gene_span']['ratio'], 3),
                  stats['boundary10']['matching_gate'], stats['gene_span']['matching_gate'], flush=True)
        results['hours'][hour] = draws
    results['finished'] = utc_now()
    results['provenance'] = runtime_record(sorted(Path(__file__).parent.glob('*.py')), inputs)
    write_json(args.output / 'summary.json', results, allow_nan=False)
    write_json(args.output / 'COMPLETE.json', dict(status='PASS',
               output_sha256={f.name: sha256(f) for f in args.output.iterdir() if f.is_file()}))


if __name__ == '__main__':
    main()
