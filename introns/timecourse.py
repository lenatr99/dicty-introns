"""Bulk (23 libraries, 0-24 h) and poly(A) (six hours) time courses."""

import argparse
import subprocess
import sys
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from . import count
from . import junction_analysis
from . import junctions
from .config import BULK_LIBRARIES, CELLRANGER_GTF, GENE_TABLE, HARMONIZED_JUNCTIONS, HARMONIZED_RUN, HARMONIZED_TIMECOURSE, REF3_GTF, ROOT, bulk_bam
from .core import Annotation
from .io import completed_inputs, hashes, read_json, runtime_record, sha256, utc_now, write_json
from .subsets import aggregate_subsets, check_cell_tables, draw_subset, exon_totals
from .summarize import abundance, aggregate, combine_tables, comparisons


POLY_HOURS = ('00', '04', '08', '12', '16', '20')


DRAWS = 5


SEED = 20260929


def bulk_libraries():
    """GSE90829 libraries by hour (23 libraries, 0-24 h)."""
    out = {}
    for r in pd.read_csv(BULK_LIBRARIES, sep='\t', dtype={'hour': str}).itertuples():
        out.setdefault(r.hour, []).append(r.run)
    return dict(sorted(out.items()))


def count_task(hour, run, output):
    count.run(Namespace(dataset='bulk', hour=hour, sample=run, bam=bulk_bam(run),
                        read2=None, chrom=None, index=None, output=output))


def junction_task(hour, run, output):
    junctions.task(Namespace(dataset='bulk', hour=hour, sample=run, bam=bulk_bam(run),
                             read2=None, chrom=None, index=None, output=output))


def run_all(output, jobs):
    output.mkdir(parents=True, exist_ok=True)
    (output / 'logs').mkdir(exist_ok=True)
    todo = [(kind, hour, run) for hour, runs in bulk_libraries().items() for run in runs
            for kind in ('counts', 'junctions')]
    assert len(todo) == 46

    def one(task):
        kind, hour, run = task
        directory = output / kind / f'bulk_{hour}_{run}'
        if (directory / 'COMPLETE.json').exists():
            return 'existing'
        with (output / 'logs' / f'{kind}_{hour}_{run}.log').open('x') as log:
            subprocess.run([sys.executable, '-m', 'introns.timecourse', 'task',
                            '--kind', kind, '--hour', hour, '--run', run, '--output', str(directory)],
                           cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
        return 'PASS'

    errors = []
    with ThreadPoolExecutor(jobs) as pool:
        futures = {pool.submit(one, t): t for t in todo}
        for i, f in enumerate(as_completed(futures), 1):
            try:
                print(utc_now(), f'{i}/{len(todo)}', *futures[f], f.result(), flush=True)
            except Exception as error:
                errors.append(dict(task=futures[f], error=repr(error)))
                print(utc_now(), 'FAILED', *futures[f], error, flush=True)
    if errors:
        write_json(output / 'ERRORS.json', errors)
        raise RuntimeError('Incomplete; see ERRORS.json')
    marker = output / 'COMPLETE.json'
    if marker.exists():
        previous = read_json(marker)
        if previous.get('status') != 'PASS' or previous.get('tasks') != len(todo):
            raise ValueError(f'Incompatible run marker: {marker}')
    else:
        write_json(marker, dict(status='PASS', tasks=len(todo), finished=utc_now()))


def comparison_summary(stats):
    return {k: dict(ratio=v['ratio'], matching_gate=v['matching_gate'], matched_pairs=v['matched_pairs'],
                    matched_fraction=v['matched_fraction'], eligible_cases=v['eligible_cases']) for k, v in stats.items()}


def bulk_summary(output, annotation, inputs):
    result = {}
    for hour, runs in bulk_libraries().items():
        dirs = [output / 'counts' / f'bulk_{hour}_{run}' for run in runs]
        jdirs = [output / 'junctions' / f'bulk_{hour}_{run}' for run in runs]
        for d in dirs + jdirs:
            inputs.update(completed_inputs(d))
        frames = [aggregate([d]) for d in dirs]
        genes, introns = combine_tables([g for g, _ in frames], [i for _, i in frames])
        stats, _ = comparisons(genes, introns, annotation, False)
        us = junction_analysis.bound(junction_analysis.eligible(annotation, junction_analysis.aggregate(jdirs)))
        libraries = {}
        for run, (g, i) in zip(runs, frames):
            s, _ = comparisons(g, i, annotation, False)
            libraries[run] = dict(abundance=abundance(g), comparisons=comparison_summary(s))
        result[hour] = dict(libraries=libraries, abundance=abundance(genes),
                            comparisons=comparison_summary(stats), junctions=us)
        print('bulk', hour, f"{result[hour]['abundance']['intronic_fraction']:.4%}",
              stats['boundary10']['ratio'], stats['boundary10']['matching_gate'], f"{us['ratio']:.4%}", flush=True)
    return result


def shard_tables(directories):
    """Sum the per-shard gene and intron tables of one poly(A) hour."""
    genes = [pd.read_csv(d / 'genes.tsv', sep='\t').set_index('gene_id') for d in directories]
    introns = [pd.read_csv(d / 'introns.tsv', sep='\t').set_index('intron_id') for d in directories]
    return combine_tables(genes, introns)


def poly_summary(annotation, inputs, selection_output=None):
    inputs.update(completed_inputs(HARMONIZED_RUN / 'summary', ['summary.json']))
    shared = read_json(HARMONIZED_RUN / 'summary/summary.json')['cohorts']
    target = shared['snap_16']['abundance']['exon']
    result = dict(exon_target=target, target_source='snapTotal 16 h exon total', hours={})
    for hour in POLY_HOURS:
        directories = [HARMONIZED_JUNCTIONS / f'poly_{hour}_chr{c}' for c in range(1, 7)]
        for d in directories:
            inputs.update(completed_inputs(d, ['cells.tsv', 'genes.tsv', 'introns.tsv',
                                               'gene_cells.tsv.gz', 'intron_cells.tsv.gz']))
        cells = pd.read_csv(directories[0] / 'cells.tsv', sep='\t')
        check_cell_tables(directories, cells)
        genes, introns = shard_tables(directories)
        full = abundance(genes)
        if hour in ('00', '16'):
            assert full == shared[f'poly_{hour}']['abundance'], f'Junction counts differ at {hour} h'
        cell_exon = exon_totals(directories, len(cells))
        assert int(cell_exon.sum()) == full['exon']
        if target > full['exon']:
            raise ValueError(f'Poly(A) {hour} h has insufficient exon depth for the fixed target')
        rng = np.random.default_rng(SEED + int(hour))
        selections, draws = [], []
        for draw in range(DRAWS):
            selected, achieved = draw_subset(cell_exon, target, rng)
            selections.append(selected)
            if selection_output is not None:
                cells.loc[selected].to_csv(selection_output / f'poly_{hour}_draw{draw}_cells.tsv', sep='\t', index=False)
            draws.append(dict(draw=draw, cells=int(selected.sum()), exon_achieved=achieved))
        gdraws, idraws = aggregate_subsets(directories, selections, genes, introns)
        for draw, g, i in zip(draws, gdraws, idraws):
            assert int(g.exon.sum()) == draw['exon_achieved']
            stats, _ = comparisons(g, i, annotation, True)
            draw.update(abundance=abundance(g), comparisons=comparison_summary(stats))
            print('poly', hour, draw['draw'], draw['cells'], f"{draw['abundance']['intronic_fraction']:.4%}",
                  stats['boundary10']['ratio'], stats['boundary10']['matching_gate'], flush=True)
        result['hours'][hour] = dict(cells=len(cells), full_depth=full, draws=draws)
    return result


def summarize(output, summary_output=None):
    assert read_json(output / 'COMPLETE.json')['status'] == 'PASS'
    target = summary_output or output / 'summary'
    target.mkdir()
    annotation = Annotation.load()
    inputs = hashes([output / 'COMPLETE.json', CELLRANGER_GTF, REF3_GTF, GENE_TABLE, BULK_LIBRARIES])
    res = dict(started=utc_now(), description=__doc__, seed=SEED, draws=DRAWS,
               bulk=bulk_summary(output, annotation, inputs), poly=poly_summary(annotation, inputs, target))
    res['provenance'] = runtime_record(sorted(Path(__file__).parent.glob('*.py')), inputs)
    write_json(target / 'summary.json', res, allow_nan=False)
    write_json(target / 'COMPLETE.json', dict(status='PASS', finished=utc_now(),
               output_sha256={p.name: sha256(p) for p in target.iterdir() if p.is_file()}))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='mode', required=True)
    t = sub.add_parser('task')
    t.add_argument('--kind', choices=('counts', 'junctions'), required=True)
    t.add_argument('--hour', required=True)
    t.add_argument('--run', required=True)
    t.add_argument('--output', type=Path, required=True)
    r = sub.add_parser('run')
    r.add_argument('--output', type=Path, default=HARMONIZED_TIMECOURSE)
    r.add_argument('--jobs', type=int, default=12)
    s = sub.add_parser('summarize')
    s.add_argument('--output', type=Path, default=HARMONIZED_TIMECOURSE)
    s.add_argument('--summary-output', type=Path, help='Fresh summary directory for a replay of existing counts')
    args = p.parse_args()
    if args.mode == 'run' and args.jobs < 1:
        p.error('--jobs must be positive')
    if args.mode == 'task':
        assert args.run in bulk_libraries()[args.hour]
        (count_task if args.kind == 'counts' else junction_task)(args.hour, args.run, args.output)
    elif args.mode == 'run':
        run_all(args.output, args.jobs)
    else:
        summarize(args.output, args.summary_output)


if __name__ == '__main__':
    main()
