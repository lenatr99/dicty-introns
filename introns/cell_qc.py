"""snapTotal-seq cell QC: remove cells more than 3 scaled MADs from their plate.

Low nuclear exon UMIs (log2), low nuclear genes detected (log2) or high mitochondrial
exon UMI percentage. Input: data/snaptotal_cell_qc.tsv. Output: results/snaptotal_cells.tsv.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from .config import SNAP_CELLS, SNAP_QC



RULES = (('nuclear_exon_umis', 'low', True), ('nuclear_genes_detected', 'low', True),
         ('pct_mito_exon_umis', 'high', False))


def outliers(values, direction, log, nmads=3):
    x = np.log2(values) if log else values
    center = np.median(x)
    spread = 1.4826 * np.median(np.abs(x - center))
    if not spread > 0:
        return pd.Series(False, index=values.index)
    return x > center + nmads * spread if direction == 'high' else x < center - nmads * spread


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', type=Path, default=SNAP_CELLS)
    args = ap.parse_args()
    qc = pd.read_csv(SNAP_QC, sep='\t', dtype={'hour': str})
    removed = pd.Series(False, index=qc.index)
    for _, group in qc.groupby(['hour', 'plate']):
        for metric, direction, log in RULES:
            removed[group.index] |= outliers(group[metric].astype(float), direction, log)
    kept = qc[~removed]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    kept[['cell', 'hour', 'plate']].to_csv(args.output, sep='\t', index=False)
    print(kept.groupby('hour').size().to_dict(), 'cells kept of', qc.groupby('hour').size().to_dict())


if __name__ == '__main__':
    main()
