"""Unspliced (U) and spliced (S) units at each annotated junction, for all libraries and six poly(A) hours."""

import argparse
import subprocess
import sys
from collections import Counter
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import as_completed
from pathlib import Path

import pysam

from . import core
from . import count
from .config import BULK_0_16, HARMONIZED_JUNCTIONS, HARMONIZED_RUN, ROOT, bulk_bam, poly_bam, snap_bam, snap_cells, snap_read2
from .core import Annotation, aligned_blocks_and_skips, set_bits, unique_primary
from .io import new_output, sha256, utc_now, write_json, write_tsv


HOURS = ('00', '04', '08', '12', '16', '20')


ANCHOR = 10


FIELDS = ('U', 'S', 'both')


EMPTY7 = (0, 0, 0, 0, 0, 0, 0)


class JunctionAnnotation(Annotation):
    """Annotation whose evidence states carry a seventh mask: exact annotated junctions."""

    def evidence(self, read):
        genes, rows = super().evidence(read)
        if not rows:
            return genes, rows
        blocks, skips = aligned_blocks_and_skips(read)
        ends = {b: b - a for a, b in blocks}
        starts = {a: b - a for a, b in blocks}
        out = []
        for gene, state in rows:
            mask = 0
            for j, (left, right) in enumerate(self.introns[gene]):
                if (left, right) in skips and ends.get(left, 0) >= ANCHOR and starts.get(right, 0) >= ANCHOR:
                    mask |= 1 << j
            out.append((gene, state + (mask,)))
        return genes, tuple(out)


def junction_calls(state):
    """Per-intron U, S and both masks for one unit (ambiguous units give nothing)."""
    intron, _, boundary10, splice, ambiguous, _, junction = state
    if ambiguous:
        return 0, 0, 0
    u = boundary10 & ~splice
    s = junction & ~intron
    return u, s, boundary10 & junction


class JunctionCounts(count.Counts):
    def __init__(self, annotation, output):
        super().__init__(annotation, output)
        self.junctions = defaultdict(Counter)
        self.jcells = defaultdict(lambda: defaultdict(set))

    def consume(self, gene, molecules):
        for (cell, _), state in molecules.items():
            for field, mask in zip(FIELDS, junction_calls(state)):
                for j in set_bits(mask):
                    self.junctions[gene, j][field] += 1
                    self.jcells[gene, j][field].add(cell)
        super().consume(gene, {k: s[:6] for k, s in molecules.items()})

    def finish(self, output):
        super().finish(output)
        write_junctions(self.annotation, output, self.junctions, self.jcells)


def write_junctions(annotation, output, junctions, jcells):
    rows = []
    for intron in annotation.catalog:
        key = intron['gene_id'], intron['ordinal']
        row = dict(intron)
        for field in FIELDS:
            row[field] = junctions[key][field]
            row[field + '_cells'] = len(jcells[key][field])
        rows.append(row)
    write_tsv(output / 'junctions.tsv', rows[0], rows)


def count_bulk_junctions(bam_path, annotation, qc):
    """Pair logic of count.count_bulk: both primary mates unioned before assignment."""
    junctions, pending = defaultdict(Counter), {}

    def consume(parts):
        if not all(part[0] for part in parts):
            return
        candidates, states = set(), {}
        for genes, rows in (part[1] for part in parts):
            candidates.update(genes)
            for gene, state in rows:
                states[gene] = tuple(x | y for x, y in zip(states.get(gene, EMPTY7), state))
        for gene, state in states.items():
            if len(candidates) > 1:
                state = state[:4] + (1,) + state[5:]
            qc['fragment_gene_units'] += 1
            for field, mask in zip(FIELDS, junction_calls(state)):
                for j in set_bits(mask):
                    junctions[gene, j][field] += 1

    with pysam.AlignmentFile(bam_path, threads=2) as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            good = unique_primary(read)
            part = (good, annotation.evidence(read) if good else None)
            if not read.is_paired or read.mate_is_unmapped:
                consume([part])
            elif read.query_name in pending:
                consume([pending.pop(read.query_name)[0], part])
            else:
                pending[read.query_name] = (part, read.is_read1)
    qc['excluded_missing_mate'] = len(pending)
    return junctions


def task(args):
    new_output(args.output)
    args.output.mkdir(parents=True)
    annotation = JunctionAnnotation.load()
    meta = dict(started=utc_now(), dataset=args.dataset, hour=args.hour, sample=args.sample,
                chrom=args.chrom, anchor=ANCHOR, code_sha256=sha256(Path(__file__)),
                count_sha256=sha256(Path(count.__file__)), core_sha256=sha256(Path(core.__file__)),
                input_files=[count.fingerprint(args.bam)])
    write_json(args.output / 'RUN_METADATA.json', meta)
    qc = Counter()
    if args.dataset == 'bulk':
        junctions = count_bulk_junctions(args.bam, annotation, qc)
        write_junctions(annotation, args.output, junctions, defaultdict(lambda: defaultdict(set)))
    else:
        # count_sc builds states from count.EMPTY and combine(); widen EMPTY for the seventh mask.
        count.EMPTY = EMPTY7
        counts = JunctionCounts(annotation, args.output)
        count.count_sc(args, annotation, counts, qc)
        counts.finish(args.output)
        qc.update(counts.qc)
    write_json(args.output / 'COMPLETE.json', dict(status='PASS', finished=utc_now(), qc=dict(qc),
               output_sha256={x.name: sha256(x) for x in args.output.iterdir() if x.is_file()}))


def index_path(output, hour):
    v1 = HARMONIZED_RUN / f'indexes/poly_{hour}.bai'
    return v1 if v1.exists() else output / 'indexes' / f'poly_{hour}.bai'


def tasks(output):
    out = []
    for hour in HOURS:
        bam = poly_bam(hour)
        for chrom in range(1, 7):
            out.append((f'poly_{hour}_chr{chrom}', ['--dataset', 'poly', '--hour', hour, '--sample', f'poly_{hour}',
                                                   '--bam', str(bam), '--chrom', f'chr{chrom}',
                                                   '--index', str(index_path(output, hour))]))
    for hour, runs in BULK_0_16:
        for run in runs:
            out.append((f'bulk_{hour}_{run}', ['--dataset', 'bulk', '--hour', hour, '--sample', run,
                        '--bam', str(bulk_bam(run))]))
    for sample, hour in snap_cells():
        out.append((f'snap_{hour}_{sample}', ['--dataset', 'snap', '--hour', hour, '--sample', sample,
                    '--bam', str(snap_bam(sample)), '--read2', str(snap_read2(sample))]))
    return out


def run_all(output, jobs, datasets=('poly', 'bulk', 'snap')):
    output.mkdir(parents=True, exist_ok=True)
    (output / 'logs').mkdir(exist_ok=True)
    (output / 'indexes').mkdir(exist_ok=True)
    missing = [h for h in HOURS if 'poly' in datasets and not index_path(output, h).exists()]
    with ThreadPoolExecutor(len(missing) or 1) as pool:
        list(pool.map(lambda h: pysam.index('-@', '3', '-o', str(index_path(output, h)),
                                            str(poly_bam(h))), missing))
    everything = tasks(output)
    todo = [t for t in everything if t[0].split('_')[0] in datasets]
    errors = []

    def one(t):
        name, options = t
        if (output / name / 'COMPLETE.json').exists():
            return name, 'existing'
        with (output / 'logs' / f'{name}.log').open('x') as log:
            subprocess.run([sys.executable, '-m', 'introns.junctions', 'task', *options,
                            '--output', str(output / name)], cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
        return name, 'PASS'

    with ThreadPoolExecutor(jobs) as pool:
        futures = {pool.submit(one, t): t[0] for t in todo}
        for i, f in enumerate(as_completed(futures), 1):
            try:
                print(utc_now(), f'{i}/{len(todo)}', *f.result(), flush=True)
            except Exception as error:
                errors.append(dict(task=futures[f], error=repr(error)))
                print(utc_now(), 'FAILED', futures[f], error, flush=True)
    if errors:
        write_json(output / 'ERRORS.json', errors)
        raise RuntimeError('Incomplete; see ERRORS.json')
    if not all((output / name / 'COMPLETE.json').exists() for name, _ in everything):
        print(utc_now(), 'Counted', ', '.join(datasets), '- other methods still to run', flush=True)
        return
    write_json(output / 'COMPLETE.json', dict(status='PASS', tasks=len(everything), finished=utc_now()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='mode', required=True)
    t = sub.add_parser('task')
    t.add_argument('--dataset', choices=('snap', 'poly', 'bulk'), required=True)
    t.add_argument('--hour', choices=HOURS, required=True)
    t.add_argument('--sample', required=True)
    t.add_argument('--bam', type=Path, required=True)
    t.add_argument('--read2', type=Path)
    t.add_argument('--chrom')
    t.add_argument('--index', type=Path)
    t.add_argument('--output', type=Path, required=True)
    r = sub.add_parser('run')
    r.add_argument('--output', type=Path, default=HARMONIZED_JUNCTIONS)
    r.add_argument('--jobs', type=int, default=14)
    r.add_argument('--datasets', nargs='+', choices=('poly', 'bulk', 'snap'), default=['poly', 'bulk', 'snap'])
    args = p.parse_args()
    if args.mode == 'task':
        if args.dataset != 'poly':
            assert args.hour in ('00', '16')
        task(args)
    else:
        run_all(args.output, args.jobs, args.datasets)


if __name__ == '__main__':
    main()
