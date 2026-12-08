"""Count every 0 h and 16 h library: 313 snapTotal-seq cells, 12 poly(A) shards, 3 bulk libraries."""

import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import as_completed
from pathlib import Path

import pysam
from .config import BULK_0_16, HARMONIZED_RUN, ROOT, bulk_bam, poly_bam, snap_bam, snap_cells, snap_read2
from .io import read_json, utc_now, write_json



DATASETS = ('poly', 'bulk', 'snap')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=HARMONIZED_RUN)
    p.add_argument('--jobs', type=int, default=12)
    p.add_argument('--datasets', nargs='+', choices=DATASETS, default=list(DATASETS),
                   help='Count only these methods now (e.g. poly(A) on the server holding its BAMs). '
                        'The run manifest always lists every task, so the rest can be added later.')
    args = p.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    (output / 'logs').mkdir(exist_ok=True)
    (output / 'indexes').mkdir(exist_ok=True)
    tasks = []
    for hour in ('00', '16'):
        bam = poly_bam(hour)
        index = output / 'indexes' / f'poly_{hour}.bai'
        if 'poly' in args.datasets and not index.exists():
            print(f'{utc_now()} Building fresh BAM index: {hour} h poly(A)', flush=True)
            pysam.index('-@', '4', '-o', str(index), str(bam))
        for chrom in range(1, 7):
            name = f'poly_{hour}_chr{chrom}'
            tasks.append((name, ['--dataset', 'poly', '--hour', hour, '--sample', f'poly_{hour}',
                                 '--bam', str(bam), '--chrom', f'chr{chrom}', '--index', str(index)]))
    for hour, runs in BULK_0_16:
        for run in runs:
            tasks.append((f'bulk_{hour}_{run}', ['--dataset', 'bulk', '--hour', hour, '--sample', run,
                          '--bam', str(bulk_bam(run))]))
    for sample, hour in snap_cells():
        tasks.append((f'snap_{hour}_{sample}', ['--dataset', 'snap', '--hour', hour, '--sample', sample,
                      '--bam', str(snap_bam(sample)), '--read2', str(snap_read2(sample))]))
    tasks = tasks[:6] + tasks[12:] + tasks[6:12]
    manifest = dict(tasks=[name for name, _ in tasks], jobs=args.jobs, started=utc_now())
    if not (output / 'RUN.json').exists():
        write_json(output / 'RUN.json', manifest)
    else:
        assert read_json(output / 'RUN.json')['tasks'] == manifest['tasks']

    def run(task):
        name, options = task
        directory = output / name
        complete = directory / 'COMPLETE.json'
        if complete.exists():
            return name, 'existing'
        if directory.exists():
            raise RuntimeError(f'Incomplete output retained at {directory}; inspect before retrying')
        with (output / 'logs' / f'{name}.log').open('x') as log:
            subprocess.run([sys.executable, '-m', 'introns.count', *options,
                            '--output', str(directory)], cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
        return name, 'PASS'

    selected = [t for t in tasks if t[0].split('_')[0] in args.datasets]
    errors = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(run, task): task[0] for task in selected}
        for i, future in enumerate(as_completed(futures), 1):
            try:
                name, status = future.result()
                print(f'{utc_now()} {i}/{len(selected)} {name}: {status}', flush=True)
            except Exception as error:
                errors.append(dict(task=futures[future], error=repr(error)))
                print(f'{utc_now()} FAILED {futures[future]}: {error}', flush=True)
    if errors:
        write_json(output / 'ERRORS.json', errors)
        raise RuntimeError('Incomplete cohort; see ERRORS.json. Do not use partial results.')
    if not all((output / name / 'COMPLETE.json').exists() for name, _ in tasks):
        print(f'{utc_now()} Counted {", ".join(args.datasets)}; other methods still to run', flush=True)
        return
    write_json(output / 'COMPLETE.json', dict(status='PASS', tasks=len(tasks), finished=utc_now()))
    print('ALL INPUTS COUNTED', flush=True)


if __name__ == '__main__':
    main()
