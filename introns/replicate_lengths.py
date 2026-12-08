"""Detected/undetected length ratios per replicate (plate, tagged replicate, library) with gene resampling."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats as scipy_stats
from .antisense import dropped_genes
from .config import HARMONIZED_JUNCTIONS, HARMONIZED_RUN, POLY_REPLICATES, RESULTS
from .core import original_annotation
from .io import completed_inputs, new_output, read_json, runtime_record, sha256, utc_now, write_json, write_tsv
from .replicates import TAGS
from .subsets import aggregate_subsets, check_cell_tables, draw_subset, exon_totals
from .summarize import calculate, candidates, combine_tables, comparisons, match


INK, GREY, GRID = '#1f1f1d', '#8a8984', '#e6e5e0'


def style():
    plt.rcParams.update({
        'figure.dpi': 120, 'savefig.dpi': 300, 'figure.facecolor': 'white',
        'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'font.size': 10, 'text.color': INK, 'axes.titlesize': 11,
        'axes.titleweight': 'semibold', 'axes.titlelocation': 'left', 'axes.titlepad': 10,
        'axes.labelsize': 9, 'axes.labelcolor': '#52514e', 'axes.edgecolor': GREY,
        'axes.linewidth': .8, 'axes.spines.top': False, 'axes.spines.right': False,
        'axes.axisbelow': True, 'axes.grid': True, 'axes.grid.axis': 'y',
        'grid.color': GRID, 'grid.linewidth': .7, 'xtick.major.size': 0,
        'xtick.labelsize': 8.5, 'ytick.labelsize': 9, 'legend.frameon': True, 'legend.edgecolor': '#c9c8c3', 'legend.fancybox': False,
        'legend.framealpha': 1, 'legend.borderpad': .6,
        'legend.fontsize': 8, 'lines.solid_capstyle': 'round',
    })


RESAMPLES = 500


SEED = 20260926


PLATE_SEED = 20261104


PRIMARY = 'boundary10'


COMPARISONS = ('boundary10', 'boundary5', 'gene_span')


HOURS = ('00', '16')


DESIGN = {
    'poly': dict(unit='tagged replicate series', independent=True,
                 basis='Tagged AX4 strains were grown and developed separately and pooled before scRNA-seq.',
                 limits='Tag is confounded with strain, and the three series share one library per '
                        'hour, so library-level effects are not part of the between-series spread.'),
    'snap': dict(unit='plate', independent=True,
                 basis='Independent plate preparations.',
                 limits='Two independent plates per time point; individual effects are shown without '
                        'a between-replicate interval under the n >= 3 reporting rule.'),
    'bulk': dict(unit='library', independent=True,
                 basis='Two biological time courses; replicate 2 at 16 h is missing.',
                 limits='Two libraries at 0 h and one at 16 h; 16 h is a within-sample association only.'),
}


def unit_record(dataset, hour, unit, genes, introns, expected, analysis='main', draw=0, cells=None):
    return dict(dataset=dataset, hour=hour, unit=unit, draw=draw, analysis=analysis, genes=genes,
                introns=introns, expected=expected, cells=cells, exon=int(genes.exon.sum()),
                single_cell=dataset != 'bulk')


def read_counts(directory):
    return (pd.read_csv(directory / 'genes.tsv', sep='\t').set_index('gene_id'),
            pd.read_csv(directory / 'introns.tsv', sep='\t').set_index('intron_id'))


def poly_units(summary, depth, inputs):
    """Regenerate the saved per-tag draws from their seed; replicate_depth kept only the ratios."""
    for hour in HOURS:
        directories = [HARMONIZED_JUNCTIONS / f'poly_{hour}_chr{c}' for c in range(1, 7)]
        for directory in directories:
            inputs.update(completed_inputs(directory, ['cells.tsv', 'gene_cells.tsv.gz', 'intron_cells.tsv.gz']))
        cells = pd.read_csv(POLY_REPLICATES / f'poly_{hour}_cells.tsv', sep='\t')
        check_cell_tables(directories, cells)
        cell_exon = exon_totals(directories, len(cells))
        target = summary['cohorts'][f'snap_{hour}']['abundance']['exon']
        rng = np.random.default_rng(depth['seed'] + int(hour))
        selections = []
        for saved, tag in zip(np.array_split(depth['hours'][hour], len(TAGS)), TAGS):
            ids = np.flatnonzero(cells.tag.eq(tag).to_numpy())
            for draw in saved:
                selected, achieved = draw_subset(cell_exon, target, rng, ids)
                assert (draw['tag'], draw['exon_achieved'], draw['cells']) == (tag, achieved, int(selected.sum()))
                selections.append(selected)
        s = HARMONIZED_RUN / 'summary'
        gdraws, idraws = aggregate_subsets(directories, selections,
                                           pd.read_csv(s / f'poly_{hour}_genes.tsv', sep='\t').set_index('gene_id'),
                                           pd.read_csv(s / f'poly_{hour}_introns.tsv', sep='\t').set_index('intron_id'))
        for draw, genes, introns in zip(depth['hours'][hour], gdraws, idraws):
            yield unit_record('poly', hour, draw['tag'], genes, introns, draw['comparisons'],
                              draw=draw['draw'], cells=draw['cells'])


def plate_units(summary, inputs, draws):
    """Whole plates, plus the deeper plate subsampled to the shallower plate's exon total."""
    tasks = read_json(HARMONIZED_RUN / 'RUN.json')['tasks']
    for hour in HOURS:
        plates = {}
        for task in sorted(t for t in tasks if t.startswith(f'snap_{hour}_')):
            directory = HARMONIZED_RUN / task
            inputs.update(completed_inputs(directory, ['genes.tsv', 'introns.tsv']))
            plates.setdefault(task.split('_')[-2], []).append(read_counts(directory))
        expected = summary['cohorts'][f'snap_{hour}']['independent_units']
        assert set(plates) == set(expected)
        totals = {}
        for plate, frames in plates.items():
            genes, introns = combine_tables(*map(list, zip(*frames)))
            totals[plate] = int(genes.exon.sum())
            yield unit_record('snap', hour, plate, genes, introns, expected[plate]['comparisons'], cells=len(frames))
        deeper = max(totals, key=totals.get)
        cell_exon = np.array([int(g.exon.sum()) for g, _ in plates[deeper]], dtype=np.int64)
        rng = np.random.default_rng(PLATE_SEED + int(hour))
        for draw in range(draws):
            selected, _ = draw_subset(cell_exon, min(totals.values()), rng)
            frames = [f for f, keep in zip(plates[deeper], selected) if keep]
            genes, introns = combine_tables(*map(list, zip(*frames)))
            yield unit_record('snap', hour, deeper, genes, introns, None, 'plate_equal_depth', draw, len(frames))


def library_units(summary, inputs):
    for hour in HOURS:
        expected = summary['cohorts'][f'bulk_{hour}']['independent_units']
        for library in expected:
            directory = HARMONIZED_RUN / f'bulk_{hour}_{library}'
            inputs.update(completed_inputs(directory, ['genes.tsv', 'introns.tsv']))
            genes, introns = read_counts(directory)
            yield unit_record('bulk', hour, library, genes, introns, expected[library]['comparisons'])


def evaluate(unit, annotation, dropped):
    """Rows for one unit and draw; replayed units must equal their saved ratios exactly."""
    result, _ = comparisons(unit['genes'], unit['introns'], annotation, unit['single_cell'])
    sensitivity = calculate(unit['genes'], unit['introns'], annotation, unit['single_cell'], dropped)[0]['comparisons']
    rows = []
    for name in COMPARISONS:
        r = result[name]
        if unit['expected'] is not None:
            saved = unit['expected'][name]
            assert (r['ratio'], r['matched_pairs']) == (saved['ratio'], saved['matched_pairs']), (unit['unit'], name)
        rows.append(dict(dataset=unit['dataset'], hour=unit['hour'], analysis=unit['analysis'], unit=unit['unit'],
                         draw=unit['draw'], comparison=name, cells=unit['cells'], exon=unit['exon'],
                         ratio=r['ratio'], matched_pairs=r['matched_pairs'], gate=r['matching_gate'],
                         ratio_antisense_excluded=sensitivity[name]['ratio'],
                         gate_antisense_excluded=sensitivity[name]['matching_gate']))
    return rows


def replicate_rows(rows):
    """One ratio per replicate: the median over its subsets, with their spread kept alongside."""
    frame = pd.DataFrame(rows)
    out = []
    keys = ['dataset', 'hour', 'analysis', 'unit', 'comparison']
    for key, part in frame.groupby(keys, sort=False):
        out.append(dict(zip(keys, key), ratio=float(part.ratio.median()), subsets=len(part),
                        subset_min=float(part.ratio.min()), subset_max=float(part.ratio.max()),
                        cells=float(part.cells.median()) if part.cells.notna().all() else None,
                        exon=float(part.exon.median()), matched_pairs=float(part.matched_pairs.median()),
                        all_gates_pass=bool(part.gate.eq('PASS').all()),
                        ratio_antisense_excluded=float(part.ratio_antisense_excluded.median()),
                        antisense_gates_pass=bool(part.gate_antisense_excluded.eq('PASS').all())))
    return out


def between_replicates(ratios, independent):
    """Geometric mean of replicate ratios, with a t interval only when the design supports one."""
    logs = np.log2(np.asarray(ratios, dtype=float))
    result = dict(replicates=len(logs), geometric_mean=float(2 ** logs.mean()),
                  minimum=float(min(ratios)), maximum=float(max(ratios)), all_above_one=bool(np.all(logs > 0)),
                  all_below_one=bool(np.all(logs < 0)),
                  t_interval_95=None, reason=None)
    if independent is None:
        result['reason'] = 'independence of the units is unconfirmed'
    elif len(logs) < 3:
        result['reason'] = f'{len(logs)} replicate(s) cannot give a usable between-replicate interval'
    else:
        half = scipy_stats.t.ppf(.975, len(logs) - 1) * logs.std(ddof=1) / np.sqrt(len(logs))
        result['t_interval_95'] = [float(2 ** (logs.mean() - half)), float(2 ** (logs.mean() + half))]
    return result


def by_parent(cases, controls):
    index = {}
    for side, rows in enumerate((cases, controls)):
        for row in rows:
            index.setdefault(row['parent_gene_id'], ([], []))[side].append(row)
    return index


def expand(index, parents, picks):
    """Case and control rows for a parent-gene draw; repeated genes get distinct IDs."""
    cases, controls = [], []
    for i, p in enumerate(picks):
        a, b = index.get(parents[p], ((), ()))
        cases += [dict(r, gene_id=f'{r["gene_id"]}#{i}') for r in a]
        controls += [dict(r, gene_id=f'{r["gene_id"]}#{i}') for r in b]
    return cases, controls


def collapse(labels, ratios):
    """Per-draw ratios of one resample → one ratio per replicate; None if any gate failed."""
    if any(r is None for r in ratios):
        return None
    return {u: float(np.median([r for label, r in zip(labels, ratios) if label == u]))
            for u in dict.fromkeys(labels)}


GROUPS = {}


def setup_worker(groups):
    GROUPS.update(groups)


def resample(args):
    name, seed = args
    group = GROUPS[name]
    parents = group['parents']
    picks = np.random.default_rng(seed).choice(len(parents), len(parents))
    ratios = []
    for index in group['indexes']:
        result, _ = match(*expand(index, parents, picks), group['keys'])
        ratios.append(result['ratio'] if result['matching_gate'] == 'PASS' else None)
    return ratios


def gene_group(units, annotation, comparison=PRIMARY):
    """Selected-comparison candidates of all draws in one method and hour."""
    indexes, labels = [], []
    for unit in units:
        keys, groups = candidates(unit['genes'], unit['introns'], annotation, unit['single_cell'])
        cases, controls, _ = groups[comparison]
        indexes.append(by_parent(sorted(cases, key=lambda r: r['gene_id']),
                                 sorted(controls, key=lambda r: r['gene_id'])))
        labels.append(unit['unit'])
    return dict(parents=sorted(set().union(*indexes)), indexes=indexes, labels=labels, keys=keys)


def gene_intervals(group, draws):
    """Percentile intervals per replicate and for their geometric mean, over passing resamples."""
    values = [v for v in (collapse(group['labels'], d) for d in draws) if v is not None]
    units = list(dict.fromkeys(group['labels']))
    limits = lambda x: [float(v) for v in np.percentile(x, [2.5, 97.5])]
    return dict(resamples=len(draws), resamples_passing=len(values),
                units={u: limits([v[u] for v in values]) for u in units},
                geometric_mean=limits([2 ** np.mean(np.log2(list(v.values()))) for v in values]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--comparison', choices=COMPARISONS, default=PRIMARY)
    p.add_argument('--output', type=Path)
    p.add_argument('--resamples', type=int, default=RESAMPLES)
    p.add_argument('--jobs', type=int, default=12)
    args = p.parse_args()
    stem = 'replicate_lengths' if args.comparison == PRIMARY else f'replicate_{args.comparison}'
    args.output = args.output or RESULTS / stem
    new_output(args.output)
    args.output.mkdir(parents=True)
    inputs = completed_inputs(HARMONIZED_RUN / 'summary', ['summary.json'])
    inputs.update(completed_inputs(POLY_REPLICATES / 'depth', ['summary.json']))
    inputs.update(completed_inputs(POLY_REPLICATES, ['poly_00_cells.tsv', 'poly_16_cells.tsv']))
    summary = read_json(HARMONIZED_RUN / 'summary/summary.json')
    depth = read_json(POLY_REPLICATES / 'depth/summary.json')
    dropped = set(dropped_genes())
    annotation = original_annotation()
    assert len(annotation.eligible) == summary['structural_genes']
    units = [*poly_units(summary, depth, inputs), *plate_units(summary, inputs, depth['draws']),
             *library_units(summary, inputs)]
    rows = [row for unit in units for row in evaluate(unit, annotation, dropped)]
    print(utc_now(), 'replayed', len(units), 'units', flush=True)
    replicates = replicate_rows(rows)
    assert all(r['all_gates_pass'] for r in replicates if r['analysis'] == 'main')

    between = {}
    for dataset in DESIGN:
        for hour in HOURS:
            values = [r['ratio'] for r in replicates if (r['dataset'], r['hour'], r['analysis'], r['comparison'])
                      == (dataset, hour, 'main', args.comparison)]
            between[f'{dataset}_{hour}'] = between_replicates(values, DESIGN[dataset]['independent'])

    groups = {f'{d}_{h}': gene_group([u for u in units if (u['dataset'], u['hour'], u['analysis']) == (d, h, 'main')],
                                     annotation, args.comparison)
              for d in DESIGN for h in HOURS}
    tasks = [(name, SEED + i) for i in range(args.resamples) for name in groups]
    draws = {name: [] for name in groups}
    with ProcessPoolExecutor(args.jobs, initializer=setup_worker, initargs=(groups,)) as pool:
        for n, ((name, _), ratios) in enumerate(zip(tasks, pool.map(resample, tasks, chunksize=2)), 1):
            draws[name].append(ratios)
            if n % 300 == 0:
                print(utc_now(), n, '/', len(tasks), flush=True)
    intervals = {name: gene_intervals(groups[name], draws[name]) for name in groups}

    for r in replicates:
        cohort = f'{r["dataset"]}_{r["hour"]}'
        main = r['comparison'] == args.comparison and r['analysis'] == 'main'
        r['gene_interval_low'], r['gene_interval_high'] = intervals[cohort]['units'][r['unit']] if main else (None, None)
    write_tsv(args.output / 'draws.tsv', rows[0], rows)
    write_tsv(args.output / 'replicates.tsv', replicates[0], replicates)
    code = Path(__file__)
    result = dict(started=utc_now(), description=__doc__, primary_comparison=args.comparison, design=DESIGN,
                  resamples=args.resamples, seed=SEED, plate_seed=PLATE_SEED, between_replicates=between,
                  gene_resampling=intervals, excluded_genes=len(dropped), code_sha256=sha256(code),
                  bulk_depth='Bulk libraries are at native depth; they have no cells to subsample.',
                  provenance=runtime_record(sorted(code.parent.glob('*.py')), inputs))
    write_json(args.output / 'summary.json', result, allow_nan=False)
    write_json(args.output / 'COMPLETE.json', dict(status='PASS', finished=utc_now(),
               output_sha256={f.name: sha256(f) for f in args.output.iterdir() if f.is_file()}))


if __name__ == '__main__':
    main()
