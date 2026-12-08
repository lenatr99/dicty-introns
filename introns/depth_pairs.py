"""Matched length pairs for the depth-matched poly(A) subsets."""

import argparse
from pathlib import Path

import pandas as pd
from .config import HARMONIZED_RUN
from .core import Annotation
from .io import completed_inputs, new_output, read_json, runtime_record, sha256, utc_now, write_json
from .subsets import aggregate_subsets, check_cell_tables, saved_selection
from .summarize import comparisons, groups, match



RUN = HARMONIZED_RUN


OUTPUT = HARMONIZED_RUN / 'depth_pairs'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=OUTPUT)
    args = p.parse_args()
    depth = read_json(RUN / 'depth/summary.json')
    assert read_json(RUN / 'depth/COMPLETE.json')['status'] == 'PASS'
    new_output(args.output)
    args.output.mkdir(parents=True)
    annotation = Annotation.load()
    res = dict(started=utc_now(), description=__doc__, code_sha256=sha256(Path(__file__)),
               depth_sha256=sha256(RUN / 'depth/summary.json'), hours={})
    inputs = completed_inputs(RUN / 'summary')
    inputs.update(completed_inputs(RUN / 'depth'))
    for hour in ('00', '16'):
        directories = [RUN / f'poly_{hour}_chr{c}' for c in range(1, 7)]
        for directory in directories:
            inputs.update(completed_inputs(directory, ['cells.tsv', 'gene_cells.tsv.gz', 'intron_cells.tsv.gz']))
        cells = pd.read_csv(directories[0] / 'cells.tsv', sep='\t')
        check_cell_tables(directories, cells)
        selections = []
        for draw in depth['hours'][hour]:
            chosen = pd.read_csv(RUN / f'depth/poly_{hour}_draw{draw["draw"]}_cells.tsv', sep='\t')
            selected = saved_selection(cells, chosen)
            assert selected.sum() == draw['cells']
            selections.append(selected)
        gtemplate = pd.read_csv(RUN / f'summary/poly_{hour}_genes.tsv', sep='\t').set_index('gene_id')
        itemplate = pd.read_csv(RUN / f'summary/poly_{hour}_introns.tsv', sep='\t').set_index('intron_id')
        gdraws, idraws = aggregate_subsets(directories, selections, gtemplate, itemplate)
        res['hours'][hour] = []
        for draw, genes, introns in zip(depth['hours'][hour], gdraws, idraws):
            stats, pairs = comparisons(genes, introns, annotation, True)
            for name in ('boundary10', 'gene_span'):
                assert stats[name] == draw['comparisons'][name], (hour, draw['draw'], name)
                pd.DataFrame(pairs[name]).to_csv(
                    args.output / f'poly_{hour}_draw{draw["draw"]}_{name}_pairs.tsv', sep='\t', index=False)
            cases, controls = groups(genes, introns, annotation, True)['boundary_controls']
            bc, _ = match(cases, controls, ('exon', 'exon_cells'))
            res['hours'][hour].append(dict(draw=draw['draw'], **{n: stats[n]['ratio'] for n in ('boundary10', 'gene_span')},
                                           boundary_controls={k: bc[k] for k in ('ratio', 'matched_pairs', 'matched_fraction', 'matching_gate')}))
            print(utc_now(), hour, draw['draw'], stats['boundary10']['ratio'], flush=True)
    res['finished'] = utc_now()
    res['provenance'] = runtime_record(sorted(Path(__file__).parent.glob('*.py')), inputs)
    write_json(args.output / 'summary.json', res, allow_nan=False)
    write_json(args.output / 'COMPLETE.json', dict(status='PASS',
               output_sha256={f.name: sha256(f) for f in args.output.iterdir() if f.is_file()}))


if __name__ == '__main__':
    main()
