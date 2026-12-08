"""0 h vs 16 h differences on the genes expressed at both times.

Shared genes pass the expression threshold of the matched comparisons at 0 h and at 16 h in the
same method. They are also split by the change of their share of I+E between the two hours. The
time courses use genes with at least 10 spliced units at every hour; steady genes are those whose
share of spliced units stays within 2-fold.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import junction_analysis, summarize
from .antisense import dropped_genes
from .config import HARMONIZED_RUN, HARMONIZED_TIMECOURSE, SHARED_GENES
from .core import original_annotation
from .io import read_json, write_json
from .significance import HOURS, METHODS, TAGS, compare_hours, junction_genes, replicate_genes, spearman
from .tag_depth import hour_draws

MIN_SPLICED = 10
BINS = (('down >4x', -np.inf, -2), ('down 1.4-4x', -2, -.5), ('steady', -.5, .5),
        ('up 1.4-4x', .5, 2), ('up >4x', 2, np.inf))


def pooled_tables(method):
    d = HARMONIZED_RUN / 'summary'
    return {h: (pd.read_csv(d / f'{method}_{h}_genes.tsv', sep='\t').set_index('gene_id'),
                pd.read_csv(d / f'{method}_{h}_introns.tsv', sep='\t').set_index('intron_id')) for h in HOURS}


def shared_genes(tables, single_cell, drop):
    sets = [set(summarize.expression_eligible(tables[h][0], single_cell).index) for h in HOURS]
    return sorted((sets[0] & sets[1]) - drop)


def fraction(g):
    return g.intron.sum() / (g.intron.sum() + g.exon.sum())


def abundance(method, tables, shared, drop):
    pooled = {h: tables[h][0].loc[shared] for h in HOURS}
    everything = {h: tables[h][0].loc[tables[h][0].index.difference(drop)] for h in HOURS}
    a, b = pooled['00'], pooled['16']
    ta, tb = a.intron + a.exon, b.intron + b.exon
    lfc = np.log2((tb / tb.sum()) / (ta / ta.sum()))
    reps = {k: g.reindex(shared, fill_value=0) for k, g in replicate_genes(method, drop).items()}
    groups = [('all genes', everything, None), ('shared', pooled, shared)]
    groups += [(name, {h: g[(lfc >= lo) & (lfc < hi)] for h, g in pooled.items()}, lfc.index[(lfc >= lo) & (lfc < hi)])
               for name, lo, hi in BINS]
    row = dict(method=method, shared_genes=len(shared))
    for name, tabs, genes in groups:
        v = {h: float(fraction(tabs[h])) for h in HOURS}
        row[name] = dict(genes=len(tabs['00']), fraction=v, fold=v['16'] / v['00'])
        if genes is not None:
            row[name]['replicates'] = compare_hours(method, {k: fraction(g.loc[genes]) for k, g in reps.items()}, log=True)
    keep = (a.intron + b.intron) > 0
    r = np.log2(((b.intron + .5) / tb) / ((a.intron + .5) / ta))[keep]
    row.update(within_gene_genes=int(keep.sum()), within_gene_median_fold=float(2 ** r.median()),
               within_gene_rising=float((r > 0).mean()))
    return row


def pooled_lengths(method, tables, shared, annotation, drop):
    out = {}
    for subset in ('all genes', 'shared'):
        for h in HOURS:
            g, i = tables[h]
            comp, _ = summarize.comparisons(g.loc[shared if subset == 'shared' else g.index.difference(drop)],
                                            i, annotation, method != 'bulk')
            for k in ('boundary10', 'gene_span'):
                out.setdefault(f'{subset} {k}', {})[f'ratio_{h}'] = comp[k]['ratio']
    for v in out.values():
        v['change_16_vs_00'] = v['ratio_16'] / v['ratio_00']
    return out


def tag_lengths(tags):
    out = {}
    for k in ('boundary10', 'gene_span'):
        v = {h: np.log(tags[tags.hour == h].set_index('unit').loc[list(TAGS), k].to_numpy()) for h in HOURS}
        out[k] = dict(**{f'ratio_{h}': float(np.exp(v[h].mean())) for h in HOURS},
                      **{f'p_vs_1_{h}': float(stats.ttest_1samp(v[h], 0).pvalue) for h in HOURS},
                      change_16_vs_00=float(np.exp(v['16'].mean() - v['00'].mean())),
                      p_16_vs_00=float(stats.ttest_rel(v['16'], v['00']).pvalue))
    return out


def us_course(tables, hours):
    S = pd.concat([t.S for t in tables], axis=1).fillna(0)
    U = pd.concat([t.U for t in tables], axis=1).fillna(0)
    keep = S.index[(S >= MIN_SPLICED).all(axis=1)]
    share = S.loc[keep] / S.loc[keep].sum(0)
    steady = keep[(share.max(1) / share.min(1)).le(2).to_numpy()]
    out = dict(hours=list(hours))
    for name, genes in (('all genes', S.index), ('shared', keep), ('steady', steady)):
        v = U.loc[genes].sum(0).to_numpy() / S.loc[genes].sum(0).to_numpy()
        rho, p = spearman(hours, v)
        out[name] = dict(genes=len(genes), us=v.tolist(), rho=rho, p=p)
    return out


def timecourses(annotation, drop):
    groups = junction_analysis.cohorts()
    hours = sorted({int(k.split('_')[1]) for k in groups if k.startswith('poly_')})
    poly = [junction_genes(groups[f'poly_{h:02d}'], drop, annotation) for h in hours]
    by_hour = {}
    for d in sorted((HARMONIZED_TIMECOURSE / 'junctions').iterdir()):
        if (d / 'junctions.tsv').exists():
            by_hour.setdefault(d.name.split('_')[1], []).append(d)
    bulk = [junction_genes(dirs, drop, annotation) for _, dirs in sorted(by_hour.items())]
    return dict(poly=us_course(poly, hours), bulk=us_course(bulk, [int(h) for h in sorted(by_hour)]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=SHARED_GENES)
    args = ap.parse_args()
    drop = dropped_genes()
    annotation = original_annotation()
    tables = {m: pooled_tables(m) for m in METHODS}
    shared = {m: shared_genes(tables[m], m != 'bulk', drop) for m in METHODS}
    target = read_json(HARMONIZED_TIMECOURSE / 'summary/summary.json')['poly']['exon_target']
    draws = pd.DataFrame([r for h in HOURS for r in hour_draws(h, annotation, target, shared['poly'])])
    tags = draws.groupby(['hour', 'unit'], sort=False)[['intronic_fraction', 'boundary10', 'gene_span']].median().reset_index()
    lengths = {m: pooled_lengths(m, tables[m], shared[m], annotation, drop) for m in ('snap', 'bulk')}
    lengths['poly'] = tag_lengths(tags)
    args.output.mkdir(parents=True, exist_ok=True)
    tags.to_csv(args.output / 'tags.tsv', sep='\t', index=False)
    write_json(args.output / 'summary.json', dict(
        shared_genes={m: len(v) for m, v in shared.items()},
        intronic_fraction={m: abundance(m, tables[m], shared[m], drop) for m in METHODS},
        lengths=lengths, us_timecourse=timecourses(annotation, drop)))


if __name__ == '__main__':
    main()
