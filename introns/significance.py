"""Confidence intervals and tests for Figures 1-6 and S1.

Intervals resample genes with replacement (2,000 resamples). Changes between 0 h and 16 h, and
trends over development, are tested across biological replicates: the three tagged poly(A)
cultures, the two snapTotal-seq plates per hour and the two bulk series. With two or fewer
replicates per hour the values are reported but not tested.

Fig 1: paired t-test on log intronic fractions across the three cultures.
Fig 2: Wilson intervals; every replicate subsampled to the same depth within a method for the
0 h vs 16 h comparison (paired t-test across cultures).
Figs 3c and 4: snapTotal-seq and bulk ratios against 1 by Wilcoxon signed-rank test on per-gene log2
ratios; poly(A) one-sample and paired t-tests on the log ratios of the three cultures at one depth.
Fig 5: Spearman correlation of U/S with hour, one value per hour (bulk: geometric mean of the series),
with permutation p values.
Fig 6: OLS intercept with HC3 standard errors, Holm over 3 contrasts.
The genes overlapping Rosengarten antisense RNAs are dropped unless --keep-antisense-overlaps.

    python -m introns.significance
    python -m introns.significance --only S1share --output results/significance_s1share
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import junction_analysis
from . import timecourse as tc
from . import summarize
from .antisense import dropped_genes
from .config import (BULK_LIBRARIES, HARMONIZED_JUNCTIONS, HARMONIZED_RUN, HARMONIZED_TIMECOURSE, POLY_REPLICATES,
                     REPLICATE_LENGTHS, SIGNIFICANCE, SNAP_CELLS, TAG_DEPTH)
from .core import original_annotation
from .io import read_json, sha256
from .subsets import aggregate_subsets, draw_subset, exon_totals
from .summarize import candidates, combine_tables, match


def resample(args):
    cases, controls, keys, seed = args
    rng = np.random.default_rng(seed)
    parents = sorted({r['parent_gene_id'] for r in cases} | {r['parent_gene_id'] for r in controls})
    by_parent = {p: ([], []) for p in parents}
    for r in cases:
        by_parent[r['parent_gene_id']][0].append(r)
    for r in controls:
        by_parent[r['parent_gene_id']][1].append(r)
    c, k = [], []
    for i, p in enumerate(rng.choice(len(parents), len(parents))):
        a, b = by_parent[parents[p]]
        c += [dict(r, gene_id=f'{r["gene_id"]}#{i}') for r in a]
        k += [dict(r, gene_id=f'{r["gene_id"]}#{i}') for r in b]
    result, _ = match(c, k, keys)
    return result['ratio'] if result['matching_gate'] == 'PASS' else None


CONTRASTS = ('second_vs_first', 'last_vs_second', 'last_vs_first')


def pairs(table, contrast, definition='eligible'):
    """One supported intron pair per gene; positions always follow transcription strand."""
    t = table[table.n >= 3]
    rank, size = ('from5', 'n') if definition == 'eligible' else ('true_from5', 'n_annotated')
    later, earlier = contrast.split('_vs_')

    def select(label):
        index = {'first': 0, 'second': 1}.get(label, t[size] - 1)
        return t[t[rank] == index].reset_index().set_index('gene_id')

    out = select(earlier).join(select(later), lsuffix='_a', rsuffix='_b', how='inner')
    out = out[(out.U_a + out.S_a >= junction_analysis.MIN_UNITS) & (out.U_b + out.S_b >= junction_analysis.MIN_UNITS)].copy()
    out['x'] = np.log2(out.length_bp_b / out.length_bp_a)
    out['y'] = np.log((out.U_b + .5) / (out.S_b + .5)) - np.log((out.U_a + .5) / (out.S_a + .5))
    return out


def fit(frame):
    if len(frame) < 3:
        raise ValueError('Insufficient supported genes for a position regression')
    design = np.column_stack([np.ones(len(frame)), frame.x.to_numpy()])
    coefficients, _, rank, _ = np.linalg.lstsq(design, frame.y.to_numpy(), rcond=None)
    if rank != 2:
        raise ValueError('Equal-length intercept is not identified by the length covariate')
    return dict(genes=len(frame), log_ratio=float(coefficients[0]), ratio=float(np.exp(coefficients[0])),
                length_slope=float(coefficients[1]))


METHODS = ('snap', 'poly', 'bulk')
HOURS = ('00', '16')
TAGS = ('act15GFP', 'mCerulean', 'mCherry')
SEED = 20261207
DETECTION_DRAWS = 50
NOT_TESTED = 'n <= 2 per hour: values reported, not tested'
TIDY = []


def tidy(figure, quantity, method, hour, series, estimate, low, high, p=None, test='', note=''):
    """One plotted point: what is needed to draw an interval or add a p-value."""
    TIDY.append(dict(figure=figure, quantity=quantity, method=method, hour=hour, series=series,
                     estimate=float(estimate), ci_low=low, ci_high=high, p=p, test=test, note=note))


def ci(values):
    return [float(x) for x in np.nanpercentile(values, [2.5, 97.5])]


def weights(rng, n, resamples):
    return rng.multinomial(n, np.full(n, 1 / n), size=resamples)


def spearman(x, y):
    """Spearman rho with a two-sided permutation p: exact when n! <= 100,000, otherwise 100,000 orderings."""
    rx = stats.rankdata(x)
    rx = (rx - rx.mean()) / np.linalg.norm(rx - rx.mean())

    def rho(v, axis=-1):
        r = stats.rankdata(v, axis=axis)
        r = r - r.mean(axis=axis, keepdims=True)
        return (r * rx).sum(axis=axis) / np.linalg.norm(r, axis=axis)
    res = stats.permutation_test((np.asarray(y, float),), rho, permutation_type='pairings', vectorized=True,
                                 n_resamples=100_000, random_state=SEED)
    return float(res.statistic), float(res.pvalue)


def bulk_series():
    d = pd.read_csv(BULK_LIBRARIES, sep='\t')
    return dict(zip(d.run, d.replicate))


def snap_plates(root):
    """{(hour, plate): [cell folders]} for the retained snapTotal-seq cells."""
    cells = pd.read_csv(SNAP_CELLS, sep='\t', dtype=str)
    plates = {}
    for r in cells.itertuples():
        plates.setdefault((r.hour, r.plate), []).append(root / f'snap_{r.hour}_{r.cell}')
    return plates


def replicate_genes(method, drop):
    """{(hour, replicate): intron and exon per gene} at 0 h and 16 h."""
    def load(path):
        g = pd.read_csv(path, sep='\t', index_col='gene_id', usecols=['gene_id', 'intron', 'exon'])
        return g.loc[g.index.difference(drop)]
    if method == 'poly':
        return {(h, tag): load(POLY_REPLICATES / f'poly_{h}_{tag}_genes.tsv') for h in HOURS for tag in TAGS}
    if method == 'snap':
        out = {}
        for key, dirs in snap_plates(HARMONIZED_RUN).items():
            total = None
            for d in dirs:
                g = load(d / 'genes.tsv')
                total = g if total is None else total.add(g, fill_value=0)
            out[key] = total.astype(np.int64)
        return out
    series = bulk_series()
    out = {}
    for h in HOURS:
        for r in tc.bulk_libraries()[h]:
            g, _ = saved_tables(HARMONIZED_TIMECOURSE / 'counts' / f'bulk_{h}_{r}')
            out[(h, f'series {series[r]} ({r})')] = g.loc[g.index.difference(drop), ['intron', 'exon']]
    return out


def compare_hours(method, values, log=False):
    """0 h vs 16 h: paired t-test across the three tagged cultures; other methods not tested."""
    v = {h: {u: x for (hh, u), x in values.items() if hh == h} for h in HOURS}
    f = np.log if log else (lambda x: np.asarray(x, float))
    out = dict(replicates={f'{h} {u}': float(x) for (h, u), x in sorted(values.items())})
    if method == 'poly':
        a, b = f([v['00'][t] for t in TAGS]), f([v['16'][t] for t in TAGS])
        out.update(p_mark=float(stats.ttest_rel(b, a).pvalue), mark_test='paired t-test across 3 tagged cultures')
    else:
        out.update(p_mark=None, mark_test=NOT_TESTED)
    return out


def gene_tables(method, drop):
    t = {h: pd.read_csv(HARMONIZED_RUN / f'summary/{method}_{h}_genes.tsv', sep='\t', index_col='gene_id') for h in HOURS}
    genes = t['00'].index.difference(drop)
    assert t['16'].index.equals(t['00'].index)
    return {h: t[h].loc[genes] for h in HOURS}


def abundance(method, drop, rng, resamples, saved):
    t = gene_tables(method, drop)
    I = np.column_stack([t[h].intron.to_numpy() for h in HOURS]).astype(float)
    T = I + np.column_stack([t[h].exon.to_numpy() for h in HOURS])
    point = I.sum(0) / T.sum(0)
    if not drop:
        for k, h in enumerate(HOURS):
            assert np.isclose(point[k], saved[f'{method}_{h}']['abundance']['intronic_fraction']), (method, h)
    w = weights(rng, len(I), resamples)
    frac = (w @ I) / (w @ T)
    fold = frac[:, 1] / frac[:, 0]
    row = dict(figure='1', method=method, genes=len(I),
               fraction_00=point[0], ci_00=ci(frac[:, 0]), fraction_16=point[1], ci_16=ci(frac[:, 1]),
               fold_16_vs_00=point[1] / point[0], fold_ci=ci(fold))
    reps = {k: g.intron.sum() / (g.intron.sum() + g.exon.sum()) for k, g in replicate_genes(method, drop).items()}
    row.update(compare_hours(method, reps, log=True))
    for k, h in enumerate(HOURS):
        tidy('1', 'intronic fraction', method, h, 'pooled', point[k], *ci(frac[:, k]),
             p=row['p_mark'] if k else None, test=row['mark_test'] if k else 'gene bootstrap interval')
    for (h, unit), v in reps.items():
        tidy('1', 'intronic fraction', method, h, unit, v, None, None, test='replicate value, full depth')
    return row


def wilson(k, n, z=1.959964):
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [float(centre - half), float(centre + half)]


def detection(method, drop, rng):
    """Pooled detection at full depth with Wilson intervals, and every replicate subsampled
    to the smallest replicate's read total within the method (median over draws)."""
    libs = replicate_genes(method, drop)
    genes = next(iter(libs.values())).index
    assert all(g.index.equals(genes) for g in libs.values())
    n = len(genes)
    counts = {k: np.concatenate([g.intron.to_numpy(), g.exon.to_numpy()]).astype(np.int64) for k, g in libs.items()}
    target = int(min(c.sum() for c in counts.values()))
    frac = {}
    for k, c in counts.items():
        vals = []
        for _ in range(DETECTION_DRAWS):
            s = rng.multivariate_hypergeometric(c, target, method='marginals') if c.sum() > target else c
            expressed = (s[:n] + s[n:]) > 0
            vals.append(((s[:n] > 0) & expressed).sum() / expressed.sum())
        frac[k] = float(np.median(vals))
    row = dict(figure='2', method=method, reads_per_replicate=target, draws=DETECTION_DRAWS,
               native_reads={f'{h} {u}': int(c.sum()) for (h, u), c in counts.items()})
    t = gene_tables(method, drop)
    for h in HOURS:
        expressed = (t[h].intron + t[h].exon) > 0
        k, m = int((t[h].intron > 0).sum()), int(expressed.sum())
        row.update({f'detected_{h}': k, f'expressed_{h}': m, f'fraction_{h}': k / m, f'ci_{h}': wilson(k, m)})
        tidy('2', 'gene detection', method, h, 'pooled, full depth', k / m, *wilson(k, m), test='Wilson interval')
    for h in HOURS:
        v = [x for (hh, _), x in frac.items() if hh == h]
        row[f'matched_fraction_{h}'] = float(np.mean(v))
        tidy('2', 'gene detection', method, h, 'equal-depth mean of replicates', np.mean(v), None, None,
             test=f'every replicate subsampled to {target} reads')
    row.update(compare_hours(method, frac))
    for (h, unit), v in frac.items():
        tidy('2', 'gene detection', method, h, f'{unit}, equal depth', v, None, None, test=f'subsampled to {target} reads')
    tidy('2', 'gene detection', method, '16 vs 00', 'equal-depth change',
         row['matched_fraction_16'] - row['matched_fraction_00'], None, None, p=row['p_mark'], test=row['mark_test'])
    return row


def pair_table(method, hour, comparison, drop):
    p = pd.read_csv(HARMONIZED_RUN / f'summary/{method}_{hour}_{comparison}_pairs.tsv', sep='\t')
    p = p[~p.case_parent_gene_id.isin(drop) & ~p.control_parent_gene_id.isin(drop)]
    return p.assign(lr=np.log2(p.case_length / p.control_length))


def weighted_median(values, w):
    order = np.argsort(values)
    v, c = values[order], np.cumsum(w[order])
    return v[np.searchsorted(c, c[-1] / 2)] if c[-1] > 0 else np.nan


def lengths(method, comparison, drop, rng, resamples, saved):
    figure = {'boundary10': '3c', 'gene_span': '4'}[comparison]
    row = dict(figure=figure, method=method, comparison=comparison)
    if method == 'poly':
        tags = pd.read_csv(TAG_DEPTH / 'tags.tsv', sep='\t', dtype={'hour': str})
        logs = {h: np.log(tags[tags.hour == h].set_index('unit').loc[list(TAGS), comparison].to_numpy()) for h in HOURS}
        for h in HOURS:
            m, s = logs[h].mean(), logs[h].std(ddof=1) / np.sqrt(3)
            q = stats.t.ppf(.975, 2)
            row.update({f'ratio_{h}': float(np.exp(m)), f'ci_{h}': np.exp([m - q * s, m + q * s]).tolist(),
                        f'p_vs_1_{h}': float(stats.ttest_1samp(logs[h], 0).pvalue),
                        f'tags_{h}': dict(zip(TAGS, np.exp(logs[h]).tolist()))})
        row.update(note='three tagged cultures at one exon depth at both hours; antisense-overlapping genes not removed',
                   change_16_vs_00=float(np.exp(logs['16'].mean() - logs['00'].mean())),
                   p_16_vs_00=float(stats.ttest_rel(logs['16'], logs['00']).pvalue),
                   mark_test='paired t-test across 3 tagged cultures (log ratios)')
        for h in HOURS:
            tidy(figure, comparison, method, h, 'geometric mean of 3 tags', row[f'ratio_{h}'], *row[f'ci_{h}'],
                 p=row[f'p_vs_1_{h}'], test='vs 1: one-sample t-test on log ratios (n = 3); t interval',
                 note='antisense-overlapping genes not removed')
            for tag, v in row[f'tags_{h}'].items():
                tidy(figure, comparison, method, h, tag, v, None, None, test='tag value at one depth',
                     note='antisense-overlapping genes not removed')
        tidy(figure, comparison, method, '16 vs 00', 'change', row['change_16_vs_00'], None, None, p=row['p_16_vs_00'],
             test=row['mark_test'])
        return row
    t = {h: pair_table(method, h, comparison, drop) for h in HOURS}
    for h in HOURS:
        p = t[h]
        point = 2 ** np.median(p.lr)
        if not drop:
            assert np.isclose(point, saved[f'{method}_{h}']['comparisons'][comparison]['ratio']), (method, h, comparison)
        per_gene = p.groupby('case_parent_gene_id').lr.mean()
        row.update({f'pairs_{h}': len(p), f'case_genes_{h}': len(per_gene), f'ratio_{h}': float(point),
                    f'p_vs_1_{h}': float(stats.wilcoxon(per_gene).pvalue)})
    genes = sorted(set(t['00'].case_parent_gene_id) | set(t['16'].case_parent_gene_id))
    index = {g: i for i, g in enumerate(genes)}
    w = weights(rng, len(genes), resamples)
    meds = {}
    for h in HOURS:
        idx = t[h].case_parent_gene_id.map(index).to_numpy()
        lr = t[h].lr.to_numpy()
        meds[h] = np.array([weighted_median(lr, w[b, idx]) for b in range(resamples)])
        row[f'ci_{h}'] = (2 ** np.array(ci(meds[h]))).tolist()
    diff = meds['16'] - meds['00']
    rep = pd.read_csv(REPLICATE_LENGTHS / 'replicates.tsv', sep='\t', dtype={'hour': str})
    rep = rep[(rep.dataset == method) & (rep.analysis == 'main') & (rep.comparison == comparison)]
    row.update(change_16_vs_00=row['ratio_16'] / row['ratio_00'], change_ci=(2 ** np.array(ci(diff))).tolist(),
               p_16_vs_00=None, mark_test=NOT_TESTED,
               replicates={f'{r.hour.zfill(2)} {r.unit}': r.ratio for r in rep.itertuples()})
    for h in HOURS:
        tidy(figure, comparison, method, h, 'pooled', row[f'ratio_{h}'], *row[f'ci_{h}'], p=row[f'p_vs_1_{h}'],
             test='vs 1: Wilcoxon signed-rank, per case gene; gene-cluster bootstrap interval (matching fixed)')
    tidy(figure, comparison, method, '16 vs 00', 'change', row['change_16_vs_00'], *row['change_ci'], p=None,
         test=NOT_TESTED)
    return row


def junction_genes(dirs, drop, annotation, expected=None):
    """Per-gene U and S over the eligible introns (the set behind the saved U/S values)."""
    t = junction_analysis.eligible(annotation, junction_analysis.aggregate(dirs))
    if expected is not None and not drop:
        assert np.isclose(t.U.sum() / t.S.sum(), expected), (dirs[0].name, t.U.sum() / t.S.sum(), expected)
    t = t[~t.gene_id.isin(drop)]
    return t.groupby('gene_id')[['U', 'S']].sum()


def us_series(tables, rng, resamples):
    """Pooled U/S at each hour with gene-bootstrap replicates."""
    genes = sorted(set().union(*(t.index for t in tables)))
    U = np.column_stack([t.U.reindex(genes, fill_value=0) for t in tables]).astype(float)
    S = np.column_stack([t.S.reindex(genes, fill_value=0) for t in tables]).astype(float)
    w = weights(rng, len(genes), resamples)
    return U.sum(0) / S.sum(0), (w @ U) / (w @ S)


def timecourse(drop, rng, resamples):
    rows = []
    annotation = original_annotation()
    groups = junction_analysis.cohorts()
    saved = json.load(open(HARMONIZED_JUNCTIONS / 'analysis/summary.json'))['cohorts']
    saved_tc = json.load(open(HARMONIZED_TIMECOURSE / 'summary/summary.json'))['bulk']
    snap = [junction_genes(groups[f'snap_{h}'], drop, annotation, saved[f'snap_{h}']['bound']['ratio']) for h in HOURS]
    point, ratio = us_series(snap, rng, resamples)
    fold = ratio[:, 1] / ratio[:, 0]
    plates = {}
    for key, dirs in snap_plates(HARMONIZED_JUNCTIONS).items():
        g = junction_genes(dirs, drop, annotation)
        plates[key] = g.U.sum() / g.S.sum()
    rows.append(dict(figure='5', method='snap', hours=[0, 16], us=point.tolist(),
                     ci=[ci(ratio[:, k]) for k in range(2)], fold_16_vs_00=float(point[1] / point[0]),
                     fold_ci=ci(fold), **compare_hours('snap', plates, log=True)))
    for k, h in enumerate(HOURS):
        tidy('5', 'U/S', 'snap', h, 'pooled', point[k], *ci(ratio[:, k]), p=None, test=NOT_TESTED if k else '')
    for (h, plate), v in plates.items():
        tidy('5', 'U/S', 'snap', h, plate, v, None, None, test='plate value')
    hours = sorted({int(k.split('_')[1]) for k in groups if k.startswith('poly_')})
    poly = [junction_genes(groups[f'poly_{h:02d}'], drop, annotation, saved[f'poly_{h:02d}']['bound']['ratio']) for h in hours]
    point, ratio = us_series(poly, rng, resamples)
    rho, p = spearman(hours, point)
    rows.append(dict(figure='5', method='poly', hours=hours, us=point.tolist(),
                     ci=[ci(ratio[:, k]) for k in range(len(hours))],
                     spearman_rho=float(rho), p_mark=float(p),
                     mark_test='Spearman across the six hourly libraries (one value per hour), exact permutation p'))
    for k, h in enumerate(hours):
        tidy('5', 'U/S', 'poly', f'{h:02d}', 'pooled', point[k], *ci(ratio[:, k]),
             p=rows[-1]['p_mark'] if k == 0 else None, test=rows[-1]['mark_test'] if k == 0 else '')
    libs, pooled, bh = [], [], []
    by_hour = {}
    for d in sorted((HARMONIZED_TIMECOURSE / 'junctions').iterdir()):
        if (d / 'junctions.tsv').exists():
            by_hour.setdefault(d.name.split('_')[1], []).append(d)
    for h, dirs in sorted(by_hour.items()):
        pooled.append(junction_genes(dirs, drop, annotation, saved_tc[h]['junctions']['ratio']))
        bh.append(int(h))
        for d in dirs:
            g = junction_genes([d], drop, annotation)
            libs.append(dict(library=d.name.split('_')[2], hour=int(h), us=g.U.sum() / g.S.sum()))
    point, ratio = us_series(pooled, rng, resamples)
    libs = pd.DataFrame(libs)
    libs['series'] = libs.library.map(bulk_series())
    assert libs.series.notna().all() and len(libs) == 23
    hourly = libs.groupby('hour').us.apply(lambda v: float(np.exp(np.log(v).mean())))
    rho, p = spearman(hourly.index.to_numpy(), hourly.to_numpy())
    rows.append(dict(figure='5', method='bulk', hours=bh, us=point.tolist(), ci=[ci(ratio[:, k]) for k in range(len(bh))],
                     libraries=len(libs), library_us=libs.to_dict('records'),
                     spearman_rho=float(rho), p_mark=float(p),
                     mark_test=f'Spearman across {len(hourly)} hours (geometric mean of the series at each hour), permutation p'))
    for k, h in enumerate(bh):
        tidy('5', 'U/S', 'bulk', f'{h:02d}', 'pooled libraries', point[k], *ci(ratio[:, k]),
             p=float(p) if k == 0 else None, test=rows[-1]['mark_test'] if k == 0 else '')
    for r in libs.itertuples():
        tidy('5', 'U/S', 'bulk', f'{r.hour:02d}', r.library, r.us, None, None)
    return rows


def saved_tables(directory):
    """Gene and intron tables of a finished count folder, checked against its output hashes."""
    complete = read_json(directory / 'COMPLETE.json')
    assert complete['status'] == 'PASS'
    for name in ('genes.tsv', 'introns.tsv'):
        assert sha256(directory / name) == complete['output_sha256'][name], directory / name
    return (pd.read_csv(directory / 'genes.tsv', sep='\t').set_index('gene_id'),
            pd.read_csv(directory / 'introns.tsv', sep='\t').set_index('intron_id'))


def length_interval(item, resamples, pool, seed):
    """Gene resampling with matching repeated, for one table pair."""
    keys, groups, comp = item
    cases, controls, _ = groups[comp]
    seeds = [(cases, controls, keys, seed + i) for i in range(resamples)]
    return [r for r in pool.map(resample, seeds, chunksize=10) if r is not None]


def share_interval(genes, rng, resamples):
    """I/(I+E) with a gene-bootstrap interval, as in Fig 1."""
    I = genes.intron.to_numpy(float)
    T = I + genes.exon.to_numpy(float)
    w = weights(rng, len(I), resamples)
    return I.sum() / T.sum(), (w @ I) / (w @ T)


def supplement(drop, resamples, pool, share_only=False):
    """S1 intronic fraction, S1a detection, S1b intron length and S1c gene span at every hour."""
    annotation = original_annotation()
    saved = json.load(open(HARMONIZED_TIMECOURSE / 'summary/summary.json'))
    rows = []

    def filtered(g, i):
        return g.loc[g.index.difference(drop)], i[~i.gene_id.isin(drop)]

    for h, runs in tc.bulk_libraries().items():
        frames = [saved_tables(HARMONIZED_TIMECOURSE / 'counts' / f'bulk_{h}_{r}') for r in runs]
        genes, introns = filtered(*combine_tables([g for g, _ in frames], [i for _, i in frames]))
        a = summarize.abundance(genes)
        if not drop:
            assert a == saved['bulk'][h]['abundance'], h
        point, boot = share_interval(genes, np.random.default_rng(SEED + int(h)), resamples)
        assert np.isclose(point, a['intronic_fraction']), h
        tidy('S1', 'intronic fraction', 'bulk', h, 'pooled libraries', point, *ci(boot), test='gene bootstrap')
        if share_only:
            continue
        k, n = a['genes_intron_detected'], a['genes_expressed']
        tidy('S1a', 'gene detection', 'bulk', h, 'pooled libraries', k / n, *wilson(k, n), test='Wilson interval')
        keys, groups = candidates(genes, introns, annotation, False)
        for comp, panel in (('boundary10', 'S1b'), ('gene_span', 'S1c')):
            point, _ = match(groups[comp][0], groups[comp][1], keys)
            if not drop:
                assert point['ratio'] == saved['bulk'][h]['comparisons'][comp]['ratio'], (h, comp)
            vals = length_interval((keys, groups, comp), resamples, pool, SEED + int(h))
            tidy(panel, comp, 'bulk', h, 'pooled libraries', point['ratio'], *ci(vals), test='gene bootstrap, matching repeated',
                 note=f'{len(vals)}/{resamples} resamples passed balance')
            rows.append(dict(figure=panel, method='bulk', hour=h, ratio=point['ratio'], ci=ci(vals)))

    target = saved['poly']['exon_target']
    for h in tc.POLY_HOURS:
        directories = [HARMONIZED_JUNCTIONS / f'poly_{h}_chr{c}' for c in range(1, 7)]
        cells = pd.read_csv(directories[0] / 'cells.tsv', sep='\t')
        genes, introns = tc.shard_tables(directories)
        cell_exon = exon_totals(directories, len(cells))
        rng = np.random.default_rng(tc.SEED + int(h))
        selections = [draw_subset(cell_exon, target, rng)[0] for _ in range(tc.DRAWS)]
        gdraws, idraws = aggregate_subsets(directories, selections, genes, introns)
        det, ratios, vals = [], {c: [] for c in ('boundary10', 'gene_span')}, {c: [] for c in ('boundary10', 'gene_span')}
        share, share_boot = [], []
        for d, (g, i) in enumerate(zip(gdraws, idraws)):
            g, i = filtered(g, i)
            a = summarize.abundance(g)
            if not drop:
                assert a == saved['poly']['hours'][h]['draws'][d]['abundance'], (h, d)
            point, boot = share_interval(g, np.random.default_rng(SEED + 100 * int(h) + d), max(1, resamples // tc.DRAWS))
            share.append(point)
            share_boot.append(boot)
            if share_only:
                continue
            det.append((a['genes_intron_detected'] / a['genes_expressed'], a['genes_intron_detected'], a['genes_expressed']))
            keys, groups = candidates(g, i, annotation, True)
            for comp in ratios:
                point, _ = match(groups[comp][0], groups[comp][1], keys)
                if not drop:
                    assert point['ratio'] == saved['poly']['hours'][h]['draws'][d]['comparisons'][comp]['ratio'], (h, d, comp)
                ratios[comp].append(point['ratio'])
                vals[comp] += length_interval((keys, groups, comp), max(1, resamples // tc.DRAWS), pool,
                                              SEED + 100 * int(h) + 10 * d)
        tidy('S1', 'intronic fraction', 'poly', h, 'depth-matched median', float(np.median(share)),
             *ci(np.concatenate(share_boot)), test='gene bootstrap, pooled over the 5 subsets',
             note=f'subset range {min(share):.5f}-{max(share):.5f}')
        if share_only:
            continue
        mid = sorted(det)[len(det) // 2]
        tidy('S1a', 'gene detection', 'poly', h, 'depth-matched median', mid[0], *wilson(mid[1], mid[2]),
             test='Wilson interval of the median subset', note=f'subset range {min(det)[0]:.4f}-{max(det)[0]:.4f}')
        for comp, panel in (('boundary10', 'S1b'), ('gene_span', 'S1c')):
            tidy(panel, comp, 'poly', h, 'depth-matched median', float(np.median(ratios[comp])), *ci(vals[comp]),
                 test='gene bootstrap with matching repeated, pooled over the 5 subsets',
                 note=f'subset range {min(ratios[comp]):.3f}-{max(ratios[comp]):.3f}')
            rows.append(dict(figure=panel, method='poly', hour=h, ratio=float(np.median(ratios[comp])), ci=ci(vals[comp])))
    return rows


def replicate_dots():
    """Light symbols in Figs 3c and 4: per plate, tag or library, intervals from replicate_lengths."""
    rep = pd.read_csv(REPLICATE_LENGTHS / 'replicates.tsv', sep='\t')
    rep = rep[(rep.analysis == 'main') & rep.comparison.isin(['boundary10', 'gene_span'])]
    for r in rep.itertuples():
        tidy({'boundary10': '3c', 'gene_span': '4'}[r.comparison], r.comparison, r.dataset, f'{int(r.hour):02d}', r.unit,
             r.ratio, None if pd.isna(r.gene_interval_low) else r.gene_interval_low,
             None if pd.isna(r.gene_interval_high) else r.gene_interval_high,
             test='gene-resampling interval (replicate_lengths)', note='antisense-overlapping genes not removed')


def hc3_intercept(frame):
    X = np.column_stack([np.ones(len(frame)), frame.x.to_numpy()])
    y = frame.y.to_numpy()
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    bread = np.linalg.inv(X.T @ X)
    h = np.einsum('ij,jk,ik->i', X, bread, X)
    meat = (X * (resid / (1 - h))[:, None] ** 2).T @ X
    se = np.sqrt((bread @ meat @ bread)[0, 0])
    tstat = beta[0] / se
    return beta[0], se, float(2 * stats.t.sf(abs(tstat), len(y) - 2))


def holm(p):
    order = np.argsort(p)
    adj, running = np.empty(len(p)), 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(p) - rank) * p[i]))
        adj[i] = running
    return adj.tolist()


def positions(drop):
    annotation = original_annotation()
    groups = junction_analysis.cohorts()
    rows = []
    for method in METHODS:
        for h in HOURS:
            table = junction_analysis.eligible(annotation, junction_analysis.aggregate(groups[f'{method}_{h}']))
            table = table[~table.gene_id.isin(drop)]
            res = []
            for contrast in CONTRASTS:
                f = pairs(table, contrast)
                est, se, p = hc3_intercept(f)
                assert np.isclose(est, fit(f)['log_ratio'])
                res.append(dict(figure='6', method=method, hour=h, contrast=contrast, genes=len(f),
                                ratio=float(np.exp(est)), ci=np.exp([est - 1.96 * se, est + 1.96 * se]).tolist(),
                                p=p))
            for r, a in zip(res, holm([r['p'] for r in res])):
                r['p_holm'] = a
                tidy('6', r['contrast'], method, h, 'pooled', r['ratio'], *r['ci'], p=a,
                     test='OLS intercept, HC3 robust SE; Holm over 3 contrasts', note=f"{r['genes']} genes")
            rows += res
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--resamples', type=int, default=2000)
    ap.add_argument('--keep-antisense-overlaps', action='store_true')
    ap.add_argument('--only', nargs='*', default=['1', '2', '3c', '4', '5', '6', 'S1'])
    ap.add_argument('--jobs', type=int, default=12)
    ap.add_argument('--output', type=Path, default=SIGNIFICANCE)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    drop = set() if args.keep_antisense_overlaps else dropped_genes()
    saved = json.load(open(HARMONIZED_RUN / 'summary/summary.json'))['cohorts']
    rows = []
    if '1' in args.only:
        rows += [abundance(m, drop, rng, args.resamples, saved) for m in METHODS]
    if '2' in args.only:
        rows += [detection(m, drop, np.random.default_rng(SEED + 2)) for m in METHODS]
    for fig, comp in (('3c', 'boundary10'), ('4', 'gene_span')):
        if fig in args.only:
            rows += [lengths(m, comp, drop, rng, args.resamples, saved) for m in METHODS]
    if '5' in args.only:
        rows += timecourse(drop, rng, args.resamples)
    if '6' in args.only:
        rows += positions(drop)
    if '3c' in args.only or '4' in args.only:
        replicate_dots()
    if 'S1' in args.only or 'S1share' in args.only:
        with ProcessPoolExecutor(args.jobs) as pool:
            rows += supplement(drop, args.resamples, pool, share_only='S1' not in args.only)
    args.output.mkdir(parents=True, exist_ok=True)
    meta = dict(resamples=args.resamples, seed=SEED, antisense_overlaps_dropped=len(drop), figures=args.only)
    (args.output / 'significance.json').write_text(json.dumps(dict(meta=meta, rows=rows), indent=1, default=float))
    pd.DataFrame(TIDY).to_csv(args.output / 'intervals.tsv', sep='\t', index=False, float_format='%.6g')
    for r in rows:
        print(json.dumps({k: v for k, v in r.items() if k not in ('library_us',)}, default=float))


if __name__ == '__main__':
    main()
