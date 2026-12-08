"""Unspliced/spliced ratios per intron and intron-position tables from junction counts."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from .config import HARMONIZED_JUNCTIONS
from .core import Annotation
from .io import new_output, read_json, sha256, utc_now, write_json



RUN = HARMONIZED_JUNCTIONS


HALF_LIVES_H = (0.9, 2.0, 4.0, 9.6)


MIN_UNITS = 20


BOOT = 1000


def cohorts():
    names = {}
    for d in sorted(RUN.iterdir()):
        if (d / 'junctions.tsv').exists():
            method, hour = d.name.split('_')[:2]
            names.setdefault(f'{method}_{hour}', []).append(d)
    return names


def aggregate(dirs):
    total = None
    for d in dirs:
        assert read_json(d / 'COMPLETE.json')['status'] == 'PASS'
        t = pd.read_csv(d / 'junctions.tsv', sep='\t').set_index('intron_id')
        total = t if total is None else total.assign(**{f: total[f] + t[f] for f in ('U', 'S', 'both')})
    return total


def eligible(annotation, t):
    ok = []
    for iid, r in t.iterrows():
        exons = annotation.exons[r.gene_id]
        j = int(r.ordinal)
        ok.append(r.length_bp >= 20 and all(b - a >= 10 for a, b in (exons[j], exons[j + 1])))
    t = t[np.array(ok)].copy()
    n = t.groupby('gene_id').ordinal.transform('count')
    plus = t.gene_id.map(lambda g: annotation.models[g]['strand'] == '+')
    rank = t.groupby('gene_id').ordinal.rank(method='first') - 1
    t['from5'] = np.where(plus, rank, n - 1 - rank)
    t['n'] = n
    return t


def position(t, rng, earlier=lambda m: 0, later=lambda m: m.n - 1, min_introns=2):
    """Within-gene contrast of the `later` intron against the `earlier` one."""
    multi = t[t.n >= min_introns]
    first = multi[multi.from5 == earlier(multi)].set_index('gene_id')
    last = multi[multi.from5 == later(multi)].set_index('gene_id')
    j = first.join(last, lsuffix='_f', rsuffix='_l', how='inner')
    j = j[(j.U_f + j.S_f >= MIN_UNITS) & (j.U_l + j.S_l >= MIN_UNITS)]
    logit = lambda u, s: np.log((u + .5) / (s + .5))
    d = (logit(j.U_l, j.S_l) - logit(j.U_f, j.S_f)).to_numpy()
    x = np.log2(j.length_bp_l / j.length_bp_f).to_numpy()

    def fit(idx):
        X = np.column_stack([np.ones(len(idx)), x[idx]])
        return np.linalg.lstsq(X, d[idx], rcond=None)[0]

    point = fit(np.arange(len(d)))
    boot = np.array([fit(rng.integers(0, len(d), len(d))) for _ in range(BOOT)])
    pooled = lambda a, b: float(a.sum() / (a.sum() + b.sum()))
    return dict(genes=int(len(d)), median_d=float(np.median(d)), share_last_higher=float((d > 0).mean()),
                intercept=float(point[0]), intercept_interval=[float(v) for v in np.percentile(boot[:, 0], [2.5, 97.5])],
                odds_ratio_last_vs_first=float(np.exp(point[0])),
                odds_ratio_interval=[float(np.exp(v)) for v in np.percentile(boot[:, 0], [2.5, 97.5])],
                length_slope=float(point[1]), length_slope_interval=[float(v) for v in np.percentile(boot[:, 1], [2.5, 97.5])],
                pooled_first=pooled(j.U_f, j.S_f), pooled_last=pooled(j.U_l, j.S_l))


def bound(t):
    u, s = int(t.U.sum()), int(t.S.sum())
    r = u / s
    per = t[t.S >= 50]
    return dict(U=u, S=s, ratio=r, introns=int(len(t)), introns_S50=int(len(per)),
                median_intron_ratio=float((per.U / per.S).median()),
                minutes={str(h): [60 * h / np.log(2) * r / 2, 60 * h / np.log(2) * r] for h in HALF_LIVES_H})


def main():
    assert read_json(RUN / 'COMPLETE.json')['status'] == 'PASS'
    output = RUN / 'analysis'
    new_output(output)
    output.mkdir()
    annotation = Annotation.load()
    rng = np.random.default_rng(20260926)
    res = dict(started=utc_now(), code_sha256=sha256(Path(__file__)), description=__doc__, cohorts={})
    for name, dirs in cohorts().items():
        t = eligible(annotation, aggregate(dirs))
        t.to_csv(output / f'{name}_introns.tsv', sep='\t')
        res['cohorts'][name] = dict(units=len(dirs), bound=bound(t), position=position(t, rng), contrasts=dict(
            last_vs_first=position(t, rng, min_introns=3),
            last_vs_second=position(t, rng, earlier=lambda m: 1, min_introns=3),
            second_vs_first=position(t, rng, later=lambda m: 1, min_introns=3)))
        print(name, json.dumps(res['cohorts'][name]['bound']['ratio']), res['cohorts'][name]['position']['odds_ratio_last_vs_first'], flush=True)
    write_json(output / 'summary.json', res, allow_nan=False)
    write_json(output / 'COMPLETE.json', dict(status='PASS', finished=utc_now(),
               output_sha256={x.name: sha256(x) for x in output.iterdir() if x.is_file()}))


if __name__ == '__main__':
    main()
