"""Genes excluded from the analysis because they overlap a Rosengarten et al. 2017 antisense RNA."""

from functools import lru_cache
from .config import CELLRANGER_GTF, REF7_GTF, ROSENGARTEN_NCRNA
from .core import eligible_genes
from .gtf import read_mapping
from .io import read_tsv



def overlaps(a, b):
    return a['chrom'] == b['chrom'] and a['start'] <= b['end'] and b['start'] <= a['end']


@lru_cache(maxsize=1)
def dropped_genes():
    """Eligible genes overlapping, on either strand, one of the retained Rosengarten loci."""
    eligible = eligible_genes()
    models = read_mapping(CELLRANGER_GTF, eligible)
    ids = {r['gene_id'] for r in read_tsv(ROSENGARTEN_NCRNA) if r['status'] == 'retained'}
    loci = read_mapping(REF7_GTF, ids)
    return frozenset(g for g in eligible for m in loci.values() if overlaps(models[g], m))
