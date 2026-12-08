"""Intronic fraction, gene detection and matched length comparisons per cohort."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from .config import HARMONIZED_RUN
from .core import Annotation
from .count import INTRON_FIELDS
from .io import read_json, sha256, write_json, write_tsv
from .matching import match_groups



def aggregate(directories):
    genes, introns = [], []
    for directory in directories:
        complete = read_json(directory / 'COMPLETE.json')
        assert complete['status'] == 'PASS'
        metadata = read_json(directory / 'RUN_METADATA.json')
        gene = pd.read_csv(directory / 'genes.tsv', sep='\t').set_index('gene_id')
        intron = pd.read_csv(directory / 'introns.tsv', sep='\t').set_index('intron_id')
        if metadata['chrom']:
            # A gene must contribute in exactly its own chromosome shard.
            chrom = intron.drop_duplicates('gene_id').set_index('gene_id').chrom
            outside = chrom.index[chrom.ne(metadata['chrom'])]
            assert gene.loc[outside].to_numpy().sum() == 0, 'Cross-chromosome duplicate counts'
        genes.append(gene)
        introns.append(intron)
    return combine_tables(genes, introns)


def combine_tables(genes, introns):
    """Sum compatible count frames while keeping the common intron annotation."""
    if not genes or len(genes) != len(introns):
        raise ValueError('Provide paired, nonempty gene and intron tables')
    numeric = [f + suffix for f in INTRON_FIELDS for suffix in ('', '_cells')]
    metadata = [c for c in introns[0] if c not in numeric]
    if any(not f.index.equals(genes[0].index) or not f.columns.equals(genes[0].columns) for f in genes):
        raise ValueError('Gene count tables have different IDs or columns')
    if any(not f[metadata].equals(introns[0][metadata]) for f in introns):
        raise ValueError('Intron count tables have different IDs or annotations')
    g = sum(genes[1:], genes[0].copy())
    i = introns[0].copy()
    i[numeric] = sum((f[numeric] for f in introns[1:]), i[numeric].copy())
    return g, i


def match(cases, controls, keys):
    result = match_groups(sorted(cases, key=lambda x: x['gene_id']),
                          sorted(controls, key=lambda x: x['gene_id']), 0, 20260926, .25, keys)
    pairs = result.pop('pairs')
    result['matched_fraction'] = len(pairs) / len(cases) if cases else None
    result['ratio'] = (float(2 ** np.median([np.log2(p['case']['length'] / p['control']['length'])
                                          for p in pairs])) if pairs else None)
    rows = []
    for p in pairs:
        row = {}
        for side in ('case', 'control'):
            for field in ('gene_id', 'parent_gene_id', 'length', 'exon', 'exon_cells'):
                row[f'{side}_{field}'] = p[side][field]
        rows.append(row)
    return result, rows


def comparisons(genes, introns, annotation, single_cell):
    keys, groups = candidates(genes, introns, annotation, single_cell)
    summaries, pair_tables = {}, {}
    for name, (cases, controls, eligible) in groups.items():
        result, pairs = match(cases, controls, keys)
        if eligible is not None:
            result['eligible_introns'] = eligible
        summaries[name], pair_tables[name] = result, pairs
    return summaries, pair_tables


def expression_eligible(genes, single_cell):
    """Shared expression threshold for primary and sensitivity comparisons."""
    return genes.loc[genes.exon.ge(20) & (genes.exon_cells.ge(5) if single_cell else True)]


def intron_candidates(eligible_genes, introns, annotation):
    """Structurally eligible introns and their parent-gene matching covariates."""
    exon = eligible_genes.exon.to_dict()
    exon_cells = eligible_genes.exon_cells.to_dict()
    for r in introns.itertuples():
        if r.gene_id not in exon:
            continue
        exons = annotation.exons[r.gene_id]
        j = int(r.ordinal)
        if r.length_bp < 20 or any(b - a < 10 for a, b in (exons[j], exons[j+1])):
            continue
        row = dict(gene_id=r.Index, parent_gene_id=r.gene_id, exon=int(exon[r.gene_id]),
                   exon_cells=int(exon_cells[r.gene_id]), length=int(r.length_bp))
        yield r, row


def candidates(genes, introns, annotation, single_cell):
    """Case and control rows for the gene-span and boundary comparisons (before matching)."""
    keys = ('exon', 'exon_cells') if single_cell else ('exon',)
    eligible_genes = expression_eligible(genes, single_cell)
    any_intronic = introns.groupby('gene_id').any_intron.sum()
    cases, controls = [], []
    for g in eligible_genes.itertuples():
        gid = g.Index
        row = dict(gene_id=gid, parent_gene_id=gid, exon=int(g.exon), exon_cells=int(g.exon_cells),
                   length=annotation.models[gid]['end'] - annotation.models[gid]['start'] + 1)
        if g.intron >= 2 and (not single_cell or g.intron_cells >= 2):
            cases.append(row)
        elif any_intronic.get(gid, 0) == 0:
            controls.append(row)
    groups = {'gene_span': (cases, controls, None)}
    targets = list(intron_candidates(eligible_genes, introns, annotation))
    for anchor in (5, 10):
        cases, controls, eligible = [], [], 0
        for r, row in targets:
            eligible += 1
            if getattr(r, f'boundary{anchor}') >= 2 and (not single_cell or getattr(r, f'boundary{anchor}_cells') >= 2):
                cases.append(row)
            elif r.any_intron == 0:
                controls.append(row)
        groups[f'boundary{anchor}'] = (cases, controls, eligible)
    return keys, groups


def abundance(genes):
    exon, intron = int(genes.exon.sum()), int(genes.intron.sum())
    expressed = genes.exon.add(genes.intron).gt(0)
    detected = expressed & genes.intron.gt(0)
    return dict(exon=exon, intron=intron, assigned=exon+intron,
                intronic_fraction=intron / (exon+intron),
                genes_expressed=int(expressed.sum()), genes_intron_detected=int(detected.sum()),
                gene_detection_fraction=float(detected.sum() / expressed.sum()),
                excluded_ambiguous_gene_units=int(genes.excluded_ambiguous.sum()),
                excluded_conflict_gene_units=int(genes.excluded_conflict.sum()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', type=Path, default=HARMONIZED_RUN)
    args = p.parse_args()
    assert read_json(args.run / 'COMPLETE.json')['status'] == 'PASS', 'Incomplete run'
    output = args.run / 'summary'
    output.mkdir()
    annotation = Annotation.load()
    tasks = read_json(args.run / 'RUN.json')['tasks']
    summary = dict(policy_version=1, structural_genes=len(annotation.eligible), cohorts={},
                   unit='cell/gene/UMI for single-cell; paired fragment for bulk',
                   source_complete_sha256=sha256(args.run / 'COMPLETE.json'),
                   analysis_code_sha256=sha256(Path(__file__)))
    for dataset in ('snap', 'poly', 'bulk'):
        for hour in ('00', '16'):
            name = f'{dataset}_{hour}'
            directories = [args.run / t for t in tasks if t.startswith(name + '_')]
            assert len(directories) == {'snap': {'00':149, '16':164}, 'poly': {'00':6, '16':6},
                                       'bulk': {'00':2, '16':1}}[dataset][hour]
            genes, introns = aggregate(directories)
            genes.to_csv(output / f'{name}_genes.tsv', sep='\t')
            introns.to_csv(output / f'{name}_introns.tsv', sep='\t')
            stats, pairs = comparisons(genes, introns, annotation, dataset != 'bulk')
            for comparison, rows in pairs.items():
                if rows:
                    write_tsv(output / f'{name}_{comparison}_pairs.tsv', rows[0], rows)
            cohort = dict(abundance=abundance(genes), comparisons=stats, independent_units={})
            groups = {}
            if dataset == 'snap':
                for d in directories:
                    plate = d.name.split('_')[-2]
                    groups.setdefault(plate, []).append(d)
            elif dataset == 'bulk':
                groups = {d.name.split('_')[-1]: [d] for d in directories}
            for unit, dirs in groups.items():
                ug, ui = aggregate(dirs)
                us, _ = comparisons(ug, ui, annotation, dataset != 'bulk')
                cohort['independent_units'][unit] = dict(abundance=abundance(ug), comparisons=us)
            summary['cohorts'][name] = cohort
            print(name, cohort['abundance'], {k:(v['ratio'],v['matching_gate'],v['matched_pairs'])
                                            for k,v in stats.items()}, flush=True)
    write_json(output / 'summary.json', summary, allow_nan=False)
    write_json(output / 'COMPLETE.json', dict(status='PASS',
               output_sha256={p.name: sha256(p) for p in output.iterdir() if p.is_file()}))


def compact_comparisons(stats):
    return {name: {k: value for k, value in row.items() if k != 'unmatched_cases'}
            for name, row in stats.items()}


def calculate(genes, introns, annotation, single_cell, dropped):
    g = genes.loc[~genes.index.isin(dropped)]
    i = introns.loc[~introns.gene_id.isin(dropped)]
    stats, pairs = comparisons(g, i, annotation, single_cell)
    return dict(genes=len(g), abundance=abundance(g),
                comparisons=compact_comparisons(stats)), pairs


def groups(genes, introns, annotation, single_cell):
    eligible_genes = expression_eligible(genes, single_cell)
    cases, primary, boundary = [], [], []
    for r, row in intron_candidates(eligible_genes, introns, annotation):
        if r.boundary10 >= 2 and (not single_cell or r.boundary10_cells >= 2):
            cases.append(row)
            continue
        if r.any_intron == 0:
            primary.append(row)
        if r.boundary5 == 0:
            boundary.append(row)
    return dict(primary=(cases, primary), boundary_controls=(cases, boundary))


if __name__ == '__main__':
    main()
