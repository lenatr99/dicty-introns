"""Reproducible cell subsets and summed counts from the sparse per-cell tables."""

from pathlib import Path

import numpy as np
import pandas as pd
from .count import INTRON_FIELDS, LABELS



CHUNK_SIZE = 500_000


def validate_cells(cells):
    if not np.array_equal(cells.cell.to_numpy(), np.arange(len(cells))):
        raise ValueError('Cell indices must be consecutive and in row order')
    if cells.barcode.isna().any() or cells.barcode.duplicated().any():
        raise ValueError('Cell barcodes must be present and unique')


def check_cell_tables(directories, cells):
    """Prevent a valid cell index from selecting the wrong barcode in another shard."""
    validate_cells(cells)
    expected = cells[['cell', 'barcode']].reset_index(drop=True)
    for directory in directories:
        actual = pd.read_csv(directory / 'cells.tsv', sep='\t', usecols=['cell', 'barcode'])
        if not actual[['cell', 'barcode']].equals(expected):
            raise ValueError(f'Cell identities differ: {directory}')


def cell_indices(chunk, n_cells):
    ids = chunk.cell.to_numpy()
    if not np.issubdtype(ids.dtype, np.integer) or np.any((ids < 0) | (ids >= n_cells)):
        raise ValueError('Sparse table contains an invalid cell index')
    return ids


def exon_totals(directories, n_cells, chunksize=CHUNK_SIZE):
    totals = np.zeros(n_cells, dtype=np.int64)
    for directory in directories:
        for chunk in pd.read_csv(directory / 'gene_cells.tsv.gz', sep='\t',
                                 usecols=['cell', 'exon'], chunksize=chunksize):
            np.add.at(totals, cell_indices(chunk, n_cells), chunk.exon.to_numpy())
    return totals


def draw_subset(cell_exon, target, rng, ids=None):
    """Closest nonempty prefix of a random cell order, with first-prefix tie breaking.

    Sampling is without replacement. If target exceeds available depth, the closest
    prefix still applies; callers report that limitation. A positive target is required.
    """
    counts = np.asarray(cell_exon)
    if (counts.ndim != 1 or not np.issubdtype(counts.dtype, np.integer)
            or target <= 0 or not np.isfinite(target) or np.any(counts < 0)):
        raise ValueError('Depth target must be positive and counts nonnegative integers')
    if ids is None:
        ids = np.arange(len(counts))
    ids = np.asarray(ids)
    if (not len(ids) or not np.issubdtype(ids.dtype, np.integer)
            or len(np.unique(ids)) != len(ids) or np.any((ids < 0) | (ids >= len(counts)))):
        raise ValueError('Candidate cells must be nonempty, unique, valid indices')
    order = rng.permutation(ids)
    cumulative = np.cumsum(counts[order], dtype=np.int64)
    n = int(np.argmin(abs(cumulative - target))) + 1
    selected = np.zeros(len(counts), dtype=bool)
    selected[order[:n]] = True
    return selected, int(cumulative[n - 1])


def saved_selection(cells, chosen):
    validate_cells(cells)
    ids = chosen.cell.to_numpy()
    if (not np.issubdtype(ids.dtype, np.integer) or len(np.unique(ids)) != len(ids)
            or np.any((ids < 0) | (ids >= len(cells)))):
        raise ValueError('Saved subset has invalid or duplicate cell indices')
    if not np.array_equal(cells.iloc[ids].barcode.to_numpy(), chosen.barcode.to_numpy()):
        raise ValueError('Saved subset barcodes do not match the source cells')
    selected = np.zeros(len(cells), dtype=bool)
    selected[ids] = True
    return selected


def aggregate_subsets(directories, selections, genes, introns, chunksize=CHUNK_SIZE):
    """Return gene/intron frames for every mask, preserving template order and metadata."""
    masks = np.asarray(selections)
    if masks.ndim != 2 or masks.dtype != bool or len(masks) == 0:
        raise ValueError('Provide at least one boolean cell-selection mask')
    if not genes.index.is_unique or not introns.index.is_unique:
        raise ValueError('Template gene and intron IDs must be unique')
    n_draws, n_cells = masks.shape
    gfields = [f + s for f in LABELS for s in ('', '_cells')]
    ifields = [f + s for f in INTRON_FIELDS for s in ('', '_cells')]
    intron_keys = pd.MultiIndex.from_frame(introns[['gene_id', 'ordinal']])
    if not intron_keys.is_unique:
        raise ValueError('Template gene/ordinal pairs must be unique')
    gc = np.zeros((n_draws, len(genes), len(gfields)), dtype=np.int64)
    ic = np.zeros((n_draws, len(introns), len(ifields)), dtype=np.int64)
    for directory in directories:
        for filename, fields, counts, index in (
                ('gene_cells.tsv.gz', LABELS, gc, genes.index),
                ('intron_cells.tsv.gz', INTRON_FIELDS, ic, intron_keys)):
            for chunk in pd.read_csv(Path(directory) / filename, sep='\t', chunksize=chunksize):
                cell = cell_indices(chunk, n_cells)
                keys = (chunk.gene_id if filename.startswith('gene_')
                        else pd.MultiIndex.from_frame(chunk[['gene_id', 'ordinal']]))
                row = index.get_indexer(keys)
                if np.any(row < 0):
                    raise ValueError(f'Unknown gene or intron in {directory / filename}')
                raw = chunk[list(fields)].to_numpy()
                if not np.issubdtype(raw.dtype, np.integer) or np.any(raw < 0):
                    raise ValueError(f'Counts must be nonnegative integers: {directory / filename}')
                values = np.empty((len(chunk), 2 * len(fields)), dtype=np.int64)
                values[:, ::2], values[:, 1::2] = raw, raw > 0
                for selected, total in zip(masks, counts):
                    keep = selected[cell]
                    np.add.at(total, row[keep], values[keep])
    gdraws, idraws = [], []
    for gcounts, icounts in zip(gc, ic):
        g, i = genes.copy(), introns.copy()
        g[gfields], i[ifields] = gcounts, icounts
        gdraws.append(g)
        idraws.append(i)
    return gdraws, idraws
