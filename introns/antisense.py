"""Genes that overlap a Rosengarten et al. 2017 antisense RNA, dropped only in the sensitivity analysis
(INTRONS_EXCLUDE_ANTISENSE=1)."""

from functools import lru_cache
from .config import CELLRANGER_GTF, EXCLUDE_ANTISENSE, REF7_GTF, ROSENGARTEN_NCRNA
from .core import eligible_genes
from .gtf import read_mapping
from .io import read_tsv



def overlaps(a, b):
    return a['chrom'] == b['chrom'] and a['start'] <= b['end'] and b['start'] <= a['end']


@lru_cache(maxsize=1)
def antisense_overlaps():
    """Eligible genes overlapping, on either strand, one of the retained Rosengarten loci."""
    eligible = eligible_genes()
    models = read_mapping(CELLRANGER_GTF, eligible)
    ids = {r['gene_id'] for r in read_tsv(ROSENGARTEN_NCRNA) if r['status'] == 'retained'}
    loci = read_mapping(REF7_GTF, ids)
    return frozenset(g for g in eligible for m in loci.values() if overlaps(models[g], m))


def dropped_genes():
    return antisense_overlaps() if EXCLUDE_ANTISENSE else frozenset()
