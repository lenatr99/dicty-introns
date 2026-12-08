"""Split poly(A) cells into the three tagged replicates using the atlas labels."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from .config import AX4_ATLAS, HARMONIZED_JUNCTIONS, HARMONIZED_RUN, POLY_REPLICATES
from .core import Annotation, atlas_barcode, atlas_cells
from .count import INTRON_FIELDS, LABELS
from .io import new_output, read_json, rel, sha256, utc_now, write_json
from .summarize import abundance, comparisons



TAGS = ('act15GFP', 'mCerulean', 'mCherry')


HOURS = ('00', '04', '08', '12', '16', '20')


SOURCE = HARMONIZED_JUNCTIONS


ENDPOINTS = HARMONIZED_RUN


OUTPUT = POLY_REPLICATES


ATLAS = AX4_ATLAS


def atlas_labels():
    frame = pd.DataFrame(atlas_cells(), columns=['barcode', 'time', 'tag'])
    frame['barcode'] = frame.barcode.map(atlas_barcode)
    frame['hour'] = frame.time.str.removesuffix('hr')
    assert not frame.duplicated(['hour', 'barcode']).any(), 'Ambiguous atlas cell identity'
    return frame[['hour', 'barcode', 'tag']]


def attach_labels(cells, labels, hour):
    assert not cells.cell.duplicated().any() and not cells.barcode.duplicated().any()
    lookup = labels.loc[labels.hour.eq(hour), ['barcode', 'tag']]
    result = cells.merge(lookup, on='barcode', how='left', validate='one_to_one', sort=False)
    assert result.tag.notna().all(), 'Counted cells missing from the atlas'
    result['assigned_replicate'] = result.tag.isin(TAGS)
    assert np.array_equal(result.cell, np.arange(len(cells)))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=OUTPUT)
    args = p.parse_args()
    new_output(args.output); args.output.mkdir(parents=True)
    labels = atlas_labels()
    labels.to_csv(args.output / 'atlas_labels.tsv', sep='\t', index=False)
    annotation = Annotation.load()
    pooled = read_json(ENDPOINTS / 'summary/summary.json')
    res = dict(started=utc_now(), description=__doc__, tags=TAGS, hours={},
               code_sha256=sha256(Path(__file__)), input_sha256={},
               atlas=dict(path=str(ATLAS), size=ATLAS.stat().st_size, mtime_ns=ATLAS.stat().st_mtime_ns),
               assignment='Existing atlas marker; user confirmed three tags identify the same replicate series across time.',
               paired_tag_changes={})
    gf = [f+s for f in LABELS for s in ('', '_cells')]
    inf = [f+s for f in INTRON_FIELDS for s in ('', '_cells')]
    for hour in HOURS:
        dirs = [SOURCE / f'poly_{hour}_chr{chrom}' for chrom in range(1, 7)]
        cells = attach_labels(pd.read_csv(dirs[0] / 'cells.tsv', sep='\t'), labels, hour)
        cells.to_csv(args.output / f'poly_{hour}_cells.tsv', sep='\t', index=False)
        groups = sorted(cells.tag.unique())
        gbase = pd.read_csv(dirs[0] / 'genes.tsv', sep='\t').set_index('gene_id')
        ibase = pd.read_csv(dirs[0] / 'introns.tsv', sep='\t').set_index('intron_id')
        gene_pos = {g: i for i, g in enumerate(gbase.index)}
        imap = {(r.gene_id, int(r.ordinal)): iid for iid, r in ibase.iterrows()}
        genes = {tag: gbase * 0 for tag in groups}
        introns = {tag: ibase.copy() for tag in groups} if hour in ('00', '16') else {}
        for frame in introns.values(): frame[inf] = 0
        expected_g = gbase * 0
        expected_i = ibase[inf] * 0
        sparse_parts = {f: [] for f in ('exon', 'intron')}
        for directory in dirs:
            complete = read_json(directory / 'COMPLETE.json')
            assert complete['status'] == 'PASS'
            sources = ['cells.tsv', 'genes.tsv', 'gene_cells.tsv.gz']
            if introns: sources += ['introns.tsv', 'intron_cells.tsv.gz']
            for filename in sources:
                digest = sha256(directory / filename)
                assert digest == complete['output_sha256'][filename], str(directory / filename)
                res['input_sha256'][rel(directory / filename)] = digest
            shard_cells = pd.read_csv(directory / 'cells.tsv', sep='\t')
            pd.testing.assert_frame_equal(shard_cells, cells[['cell', 'barcode']])
            expected_g += pd.read_csv(directory / 'genes.tsv', sep='\t').set_index('gene_id')
            for chunk in pd.read_csv(directory / 'gene_cells.tsv.gz', sep='\t', chunksize=500000):
                chunk['tag'] = cells.tag.to_numpy()[chunk.cell.to_numpy()]
                for field in LABELS: chunk[field+'_cells'] = chunk[field].gt(0).astype(int)
                for tag, part in chunk.groupby('tag', observed=True):
                    totals = part.groupby('gene_id')[gf].sum()
                    genes[tag].loc[totals.index, gf] += totals
                rr = chunk.cell.to_numpy(); cc = chunk.gene_id.map(gene_pos).to_numpy()
                for f in sparse_parts:
                    nonzero = chunk[f].to_numpy() > 0
                    sparse_parts[f].append(sp.coo_matrix((chunk[f].to_numpy()[nonzero], (rr[nonzero], cc[nonzero])),
                                                        shape=(len(cells), len(gbase))).tocsr())
            if introns:
                expected_i += pd.read_csv(directory / 'introns.tsv', sep='\t').set_index('intron_id')[inf]
                for chunk in pd.read_csv(directory / 'intron_cells.tsv.gz', sep='\t', chunksize=500000):
                    chunk['tag'] = cells.tag.to_numpy()[chunk.cell.to_numpy()]
                    chunk['intron_id'] = [imap[g,j] for g,j in zip(chunk.gene_id,chunk.ordinal)]
                    for field in INTRON_FIELDS: chunk[field+'_cells'] = chunk[field].gt(0).astype(int)
                    for tag, part in chunk.groupby('tag', observed=True):
                        totals = part.groupby('intron_id')[inf].sum()
                        introns[tag].loc[totals.index, inf] += totals
        pd.testing.assert_frame_equal(sum(genes.values()), expected_g)
        if introns: pd.testing.assert_frame_equal(sum(frame[inf] for frame in introns.values()), expected_i)
        for field, pieces in sparse_parts.items():
            matrix = sum(pieces[1:], pieces[0]).tocsr()
            assert np.array_equal(np.asarray(matrix.sum(axis=0)).ravel(), expected_g[field].to_numpy())
            sp.save_npz(args.output / f'poly_{hour}_{field}.npz', matrix)
        expected_g.to_csv(args.output / f'poly_{hour}_genes.tsv', sep='\t')
        if hour in ('00', '16'):
            assert abundance(expected_g) == pooled['cohorts'][f'poly_{hour}']['abundance']
        hres = dict(cells=len(cells), assigned_cells=int(cells.assigned_replicate.sum()),
                    pooled=abundance(expected_g), groups={})
        for tag in groups:
            entry = dict(cells=int(cells.tag.eq(tag).sum()), abundance=abundance(genes[tag]))
            genes[tag].to_csv(args.output / f'poly_{hour}_{tag}_genes.tsv', sep='\t')
            if tag in TAGS and introns:
                stats, pairs = comparisons(genes[tag], introns[tag], annotation, True)
                entry['comparisons'] = stats
                introns[tag].to_csv(args.output / f'poly_{hour}_{tag}_introns.tsv', sep='\t')
                for name, rows in pairs.items():
                    pd.DataFrame(rows).to_csv(args.output / f'poly_{hour}_{tag}_{name}_pairs.tsv',sep='\t',index=False)
            hres['groups'][tag] = entry
        res['hours'][hour] = hres
        print(utc_now(), hour, hres['assigned_cells'], '/', hres['cells'],
              {t: round(hres['groups'][t]['abundance']['intronic_fraction']*100, 3) for t in TAGS}, flush=True)
    for tag in TAGS:
        a,b=[res['hours'][h]['groups'][tag]['abundance']['intronic_fraction'] for h in ('00','16')]
        res['paired_tag_changes'][tag]=dict(fraction_00=a,fraction_16=b,fold=b/a,percentage_point_change=100*(b-a))
    res['finished']=utc_now()
    write_json(args.output/'summary.json',res,allow_nan=False)
    write_json(args.output/'COMPLETE.json',dict(status='PASS',output_sha256={p.name:sha256(p) for p in args.output.iterdir() if p.is_file()}))


if __name__ == '__main__':
    main()
