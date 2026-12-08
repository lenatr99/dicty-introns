"""Small file helpers and provenance records."""

import csv
import hashlib
import json
import os
import platform
import sys
from datetime import datetime
from datetime import timezone
from importlib.metadata import distributions
from pathlib import Path
from .config import ROOT



def rel(path):
    path = Path(path).resolve()
    return str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)


def sha256(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def hashes(paths):
    """Provenance record {repo-relative path: sha256}."""
    return {rel(p): sha256(p) for p in paths}


def read_tsv(path, key=None):
    """Rows as dicts; with key, a dict keyed by that column that must be nonempty and unique."""
    with Path(path).open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if key is None:
        return rows
    by_key = {row[key]: row for row in rows}
    if not rows or len(by_key) != len(rows):
        raise ValueError(f'{path} must have nonempty, unique {key} values')
    return by_key


def write_tsv(path, columns, rows, mode='x'):
    """Tab-separated table with '\\n' line endings; refuses to overwrite by default."""
    with Path(path).open(mode, newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data, mode='x', allow_nan=True):
    with Path(path).open(mode) as handle:
        handle.write(json.dumps(data, indent=2, allow_nan=allow_nan) + '\n')


def read_json(path):
    return json.loads(Path(path).read_text())


def new_output(path, allow_empty_dir=False):
    """Refuse to reuse an existing output file or directory."""
    path = Path(path)
    if path.exists() and not (allow_empty_dir and path.is_dir() and not any(path.iterdir())):
        raise FileExistsError(f'Use a new output path: {path}')
    return path


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def completed_inputs(directory, names=None):
    """Verify selected files against their completion marker; return their hashes.

    With no names, check every output. Explicit exceptions remain active under
    Python's optimization flag, unlike assertions used only for scientific audits.
    """
    directory = Path(directory)
    marker = directory / 'COMPLETE.json'
    complete = read_json(marker)
    if complete.get('status') != 'PASS':
        raise ValueError(f'Incomplete input: {directory}')
    recorded = complete['output_sha256']
    names = list(recorded) if names is None else names
    paths = []
    for name in names:
        path = directory / name
        if name not in recorded or not path.is_file() or sha256(path) != recorded[name]:
            raise ValueError(f'Changed or unrecorded input: {path}')
        paths.append(path)
    return hashes([marker, *paths])


def runtime_record(code_paths, inputs=None):
    packages = dict(sorted((d.metadata['Name'], d.version) for d in distributions() if d.metadata['Name']))
    return dict(python=sys.version, executable=sys.executable, platform=platform.platform(),
                packages=packages,
                threads={k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'NUMBA_NUM_THREADS')},
                code_sha256=hashes([Path(__file__), *code_paths]), input_sha256=inputs or {})
