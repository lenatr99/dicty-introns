"""Poly(A) cell subsets at the snapTotal-seq exon depth (five draws per hour)."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from .config import HARMONIZED_RUN
from .core import Annotation
from .io import completed_inputs, read_json, runtime_record, sha256, write_json
from .subsets import aggregate_subsets, check_cell_tables, draw_subset, exon_totals
from .summarize import abundance, comparisons



def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', type=Path, default=HARMONIZED_RUN)
    p.add_argument('--output', type=Path, help='Fresh output directory; default: <run>/depth')
    p.add_argument('--draws', type=int, default=5)
    args = p.parse_args()
    if args.draws < 1:
        p.error("--draws must be positive")
    summary_dir = args.run / 'summary'
    summary = read_json(summary_dir / 'summary.json')
    assert read_json(summary_dir / 'COMPLETE.json')['status'] == 'PASS'
    output = args.output or args.run / 'depth'
    output.mkdir()
    annotation = Annotation.load()
    results = dict(seed=20260926, draws=args.draws, hours={}, description=__doc__,
                   summary_sha256=sha256(summary_dir / 'summary.json'), code_sha256=sha256(Path(__file__)))
    inputs = completed_inputs(summary_dir)
    for hour in ('00', '16'):
        directories = [args.run / f'poly_{hour}_chr{c}' for c in range(1, 7)]
        for directory in directories:
            inputs.update(completed_inputs(directory, ['cells.tsv', 'gene_cells.tsv.gz', 'intron_cells.tsv.gz']))
        cells = pd.read_csv(directories[0] / 'cells.tsv', sep='\t')
        check_cell_tables(directories, cells)
        cell_exon = exon_totals(directories, len(cells))
        full = summary['cohorts'][f'poly_{hour}']['abundance']['exon']
        assert int(cell_exon.sum()) == full
        target = summary['cohorts'][f'snap_{hour}']['abundance']['exon']
        rng = np.random.default_rng(20260926 + int(hour))
        selections, draws = [], []
        for draw in range(args.draws):
            selected, achieved = draw_subset(cell_exon, target, rng)
            n = int(selected.sum())
            selections.append(selected)
            draws.append(dict(draw=draw, cells=n, exon_target=target,
                              exon_achieved=achieved,
                              relative_depth_error=float((achieved-target)/target),
                              target_exceeds_available=target > full))
            cells.loc[selected].to_csv(output / f'poly_{hour}_draw{draw}_cells.tsv', sep='\t', index=False)
        gtemplate = pd.read_csv(summary_dir / f'poly_{hour}_genes.tsv', sep='\t').set_index('gene_id')
        itemplate = pd.read_csv(summary_dir / f'poly_{hour}_introns.tsv', sep='\t').set_index('intron_id')
        gdraws, idraws = aggregate_subsets(directories, selections, gtemplate, itemplate)
        for draw, genes, introns in zip(draws, gdraws, idraws):
            assert int(genes.exon.sum()) == draw['exon_achieved']
            stats, _ = comparisons(genes, introns, annotation, True)
            draw.update(abundance=abundance(genes), comparisons=stats)
            print(hour, draw['draw'], draw['cells'], draw['exon_achieved'],
                  stats['boundary10']['ratio'], stats['boundary10']['matching_gate'], flush=True)
        results['hours'][hour] = draws
    results['provenance'] = runtime_record(sorted(Path(__file__).parent.glob('*.py')), inputs)
    write_json(output / 'summary.json', results, allow_nan=False)
    write_json(output / 'COMPLETE.json', dict(status='PASS',
               output_sha256={p.name: sha256(p) for p in output.iterdir() if p.is_file()}))


if __name__ == '__main__':
    main()
