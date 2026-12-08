"""RNA velocity with tag-restricted shuffles (Table 1)."""

import argparse
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from .antisense import dropped_genes
from .config import POLY_REPLICATES
from .io import completed_inputs, new_output, read_json, runtime_record, sha256, utc_now, write_json
from .junctions import HOURS
from .replicates import TAGS
from .subsets import validate_cells



SEED = 20260928


_CACHE = {}


DIRECTION_TOLERANCE_H = 1e-8


def collection_hour_delta(transition, hour):
    """Expected hour difference without subtracting two nearly equal large values.

    Float32 transition rows need not sum to exactly one. Computing T @ hour - hour
    can therefore give a direction even when every successor has the same hour.
    Average the differences directly, normalizing nonempty rows in float64.
    """
    matrix = transition.tocoo()
    hour = np.asarray(hour, dtype=np.float64)
    weights = matrix.data.astype(np.float64)
    mass = np.bincount(matrix.row, weights=weights, minlength=len(hour))
    delta = np.bincount(matrix.row, weights=weights * (hour[matrix.col] - hour[matrix.row]),
                        minlength=len(hour))
    return np.divide(delta, mass, out=np.zeros_like(delta), where=mass > 0)


def build(source, per_tag_hour=666, drop_antisense=False):
    import anndata as ad
    parts, metadata = [], []
    genes = None
    rng = np.random.default_rng(SEED)
    for hour in HOURS:
        cells = pd.read_csv(source / f'poly_{hour}_cells.tsv', sep='\t')
        validate_cells(cells)
        hour_genes = pd.read_csv(source / f'poly_{hour}_genes.tsv', sep='\t').gene_id.tolist()
        if genes is None: genes = hour_genes
        assert genes == hour_genes
        chosen = []
        for tag in TAGS:
            ids = cells.loc[cells.tag.eq(tag), 'cell'].to_numpy()
            assert len(ids) >= per_tag_hour, (hour, tag, len(ids))
            chosen.extend(rng.choice(ids, per_tag_hour, replace=False))
        chosen = np.sort(chosen)
        parts.append({f: sp.load_npz(source / f'poly_{hour}_{f}.npz')[chosen].astype(np.float32)
                      for f in ('exon', 'intron')})
        obs = cells.iloc[chosen].copy()
        obs['hour'] = int(hour)
        obs.index = [f'{hour}_{b}' for b in obs.barcode]
        metadata.append(obs)
    E,I = [sp.vstack([p[f] for p in parts]).tocsr() for f in ('exon','intron')]
    obs = pd.concat(metadata)
    adata = ad.AnnData(X=E.copy(), obs=obs, var=pd.DataFrame(index=genes), layers={'spliced':E,'unspliced':I})
    if drop_antisense:

        adata = adata[:, ~adata.var_names.isin(dropped_genes())].copy()
    return adata


def fit(base):
    import scvelo as scv
    scv.settings.verbosity = 0
    a = base.copy()
    scv.pp.filter_and_normalize(a, min_shared_counts=20, n_top_genes=2000)
    scv.pp.moments(a,n_pcs=30,n_neighbors=30)
    scv.tl.velocity(a,mode='stochastic')
    scv.tl.velocity_graph(a,n_jobs=1,show_progress_bar=False)
    transition = scv.utils.get_transition_matrix(a)
    hour = a.obs.hour.to_numpy().astype(float)
    delta = collection_hour_delta(transition, hour)
    def metrics(mask):
        middle = mask & np.isin(hour, [4,8,12,16])
        return dict(share_later_middle=float((delta[middle]>DIRECTION_TOLERANCE_H).mean()),mean_delta_middle=float(delta[middle].mean()),
                    by_hour={str(int(h)):dict(cells=int((mask & (hour==h)).sum()),
                                             share_later=float((delta[mask & (hour==h)]>DIRECTION_TOLERANCE_H).mean()),
                                             mean_delta=float(delta[mask & (hour==h)].mean())) for h in np.unique(hour)})
    return dict(**metrics(np.ones(len(hour),dtype=bool)), by_tag={t:metrics(a.obs.tag.eq(t).to_numpy()) for t in TAGS},
                velocity_genes=int(a.var.velocity_genes.sum()), genes_after_filter=a.n_vars), delta


def shuffle_within_tags(matrix, tags, rng):
    rows,cols,values=[],[],[]
    tags=np.asarray(tags)
    if len(tags) != matrix.shape[0] or not np.isin(tags, TAGS).all():
        raise ValueError('Every shuffled cell must have a recognized replicate tag')
    for tag in TAGS:
        ids=np.flatnonzero(tags==tag)
        sub=matrix[ids].tocsc(copy=True)
        for j in range(sub.shape[1]):
            lo,hi=sub.indptr[j:j+2]
            sub.indices[lo:hi]=rng.choice(len(ids),hi-lo,replace=False)
        coo=sub.tocoo()
        rows.append(ids[coo.row]);cols.append(coo.col);values.append(coo.data)
    out=sp.coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=matrix.shape).tocsr()
    for tag in TAGS:
        keep=tags==tag
        assert np.array_equal(np.asarray(matrix[keep].sum(0)), np.asarray(out[keep].sum(0)))
        assert np.array_equal(np.asarray((matrix[keep]>0).sum(0)),np.asarray((out[keep]>0).sum(0)))
    return out


def worker(args):
    source, per_tag_hour, seed, *rest = args
    drop_antisense = bool(rest and rest[0])
    warnings.filterwarnings('ignore')
    key = (str(Path(source).resolve()), per_tag_hour, drop_antisense)
    if _CACHE.get('key') != key:
        _CACHE.clear()
        _CACHE.update(key=key, base=build(source, per_tag_hour, drop_antisense))
    base = _CACHE['base']
    null=base.copy()
    null.layers['unspliced']=shuffle_within_tags(base.layers['unspliced'],base.obs.tag,np.random.default_rng(seed))
    stats,_=fit(null)
    return dict(seed=seed,**stats)


def distribution(values, observed):
    values=np.asarray(values)
    if not len(values) or not np.isfinite(values).all() or not np.isfinite(observed):
        raise ValueError('Null distribution requires finite observations and at least one finite null')
    return dict(mean=float(values.mean()),q=np.percentile(values,[2.5,50,97.5]).tolist(),
                empirical_p=float((1+(values>=observed).sum())/(1+len(values))))


def main():
    warnings.filterwarnings('ignore')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=POLY_REPLICATES)
    p.add_argument('--output',type=Path,default=POLY_REPLICATES/'velocity')
    p.add_argument('--n',type=int,default=100)
    p.add_argument('--jobs',type=int,default=6)
    p.add_argument('--per-tag-hour',type=int,default=666)
    p.add_argument('--keep-antisense-overlaps',action='store_true')
    args=p.parse_args()
    if min(args.n, args.jobs, args.per_tag_hour) < 1:
        p.error('--n, --jobs and --per-tag-hour must be positive')
    inputs = completed_inputs(args.source, ['summary.json',
        *(f'poly_{hour}_{name}' for hour in HOURS for name in
          ('cells.tsv', 'genes.tsv', 'exon.npz', 'intron.npz'))])
    assert read_json(args.source/'COMPLETE.json')['status']=='PASS'
    new_output(args.output);args.output.mkdir()
    base=build(args.source,args.per_tag_hour,not args.keep_antisense_overlaps)
    base.obs.to_csv(args.output/'selected_cells.tsv',sep='\t')
    print(utc_now(),'Fitting observed',base.shape,flush=True)
    observed,delta=fit(base)
    pd.DataFrame(dict(hour=base.obs.hour,tag=base.obs.tag,delta=delta),index=base.obs.index).to_csv(args.output/'cell_deltas.tsv',sep='\t')
    write_json(args.output/'observed.json',observed,allow_nan=False)
    print(utc_now(),'Observed:',observed,flush=True)
    nulls=[]
    with ProcessPoolExecutor(args.jobs) as pool:
        for result in pool.map(worker,[(args.source,args.per_tag_hour,SEED+1000+i,not args.keep_antisense_overlaps) for i in range(args.n)]):
            nulls.append(result)
            write_json(args.output/f'null_{len(nulls):03d}.json',result,allow_nan=False)
            print(utc_now(),len(nulls),'/',args.n,result['share_later_middle'],flush=True)
    fields=('share_later_middle','mean_delta_middle')
    summary=dict(finished=utc_now(),description=__doc__,source_summary_sha256=sha256(args.source/'summary.json'),
                 code_sha256=sha256(Path(__file__)),n=args.n,cells=base.n_obs,cells_per_tag_hour=args.per_tag_hour,
                 seed=SEED,antisense_overlaps_dropped=not args.keep_antisense_overlaps,genes=base.n_vars,direction_tolerance_h=DIRECTION_TOLERANCE_H,
                 direction_calculation='row-normalized weighted collection-hour differences in float64',observed=observed,
                 null={f:distribution([r[f] for r in nulls],observed[f]) for f in fields},
                 by_tag={t:{f:distribution([r['by_tag'][t][f] for r in nulls],observed['by_tag'][t][f]) for f in fields} for t in TAGS})
    summary['provenance'] = runtime_record(sorted(Path(__file__).parent.glob('*.py')), inputs)
    write_json(args.output/'summary.json',summary,allow_nan=False)
    write_json(args.output/'COMPLETE.json',dict(status='PASS',output_sha256={f.name:sha256(f) for f in args.output.iterdir() if f.is_file()}))
    print(utc_now(),'Complete',summary['null'],flush=True)


if __name__ == '__main__':
    main()
