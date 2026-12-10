"""Paths to references, shipped tables, large inputs and results."""

import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REFERENCES = ROOT / 'references'
DATA = ROOT / 'data'
INPUTS = Path(os.environ.get('INTRONS_INPUTS') or ROOT / 'inputs')
RESULTS = Path(os.environ.get('INTRONS_RESULTS') or ROOT / 'results')
EXCLUDE_ANTISENSE = os.environ.get('INTRONS_EXCLUDE_ANTISENSE') == '1'

REF3_GTF = REFERENCES / 'dd_chrFL_2024.gtf.gz'
CELLRANGER_GTF = REFERENCES / 'dd_chrP4FL_240416.gtf.gz'
REF7_GTF = REFERENCES / 'reference7.gtf.gz'
ROSENGARTEN_NCRNA = REFERENCES / 'rosengarten_2017_loci.tsv'

SNAP_QC = DATA / 'snaptotal_cell_qc.tsv'
AX4_ATLAS = DATA / 'ax4_atlas_cells.tsv.gz'
BULK_LIBRARIES = DATA / 'gse90829_libraries.tsv'

AX4_BAMS = Path(os.environ.get('AX4_BAMS') or INPUTS / 'ax4')
SNAP_BAMS = Path(os.environ.get('SNAP_BAMS') or INPUTS / 'snaptotal')
SNAP_FASTQ = Path(os.environ.get('SNAP_FASTQ') or INPUTS / 'snaptotal_fastq')
BULK_BAMS = RESULTS / 'gse90829'

GENE_TABLE = RESULTS / 'gene_table.tsv'
SNAP_CELLS = RESULTS / 'snaptotal_cells.tsv'
HARMONIZED_RUN = RESULTS / 'counts'
HARMONIZED_JUNCTIONS = RESULTS / 'junctions'
POLY_REPLICATES = RESULTS / 'replicates'
HARMONIZED_TIMECOURSE = RESULTS / 'timecourse'
REPLICATE_LENGTHS = RESULTS / 'replicate_lengths'
TAG_DEPTH = RESULTS / 'tag_depth'
SHARED_GENES = RESULTS / 'shared_genes'
SIGNIFICANCE = RESULTS / 'significance'
FIGURES = RESULTS / 'figures'


def poly_bam(hour):
    return AX4_BAMS / f'{hour}hr' / 'possorted_genome_bam.bam'


def bulk_bam(run):
    return BULK_BAMS / run / f'{run}.sorted.bam'


def snap_bam(cell):
    return SNAP_BAMS / cell / 'unique.primary.bam'


def snap_read2(cell):
    return SNAP_FASTQ / f'{cell}_2.fq.gz'


def snap_cells():
    """Retained snapTotal cells as (cell, hour), written by cell_qc."""
    with open(SNAP_CELLS) as handle:
        rows = [line.rstrip('\n').split('\t') for line in handle][1:]
    return [(cell, hour) for cell, hour, *_ in rows]


BULK_0_16 = (('00', ('SRR5099643', 'SRR5099656')), ('16', ('SRR5099651',)))
