# dicty-introns

Code for *Unspliced RNA is scarce in the* Dictyostelium discoideum *transcriptome*
(Trnovec, Katoh-Kurasawa, Luo, Niu, Zong, Zupan and Shaulsky, in preparation).

The code counts exonic and intronic reads in three kinds of data and produces every number,
figure and table in the paper:

- snapTotal-seq of single AX4 cells at 0 h and 16 h (this study, GEO accession to be added);
- 10x Genomics poly(A) scRNA-seq of AX4, 0–20 h (Katoh-Kurasawa et al. 2026, GEO GSE305468);
- bulk rRNA-depleted RNA-seq of AX4, 0–24 h (Rosengarten et al. 2017, GEO GSE90829).

## Installation

```bash
conda env create -f environment.yml
conda activate dicty-introns
```

Run every command from the repository root.

## Contents

| Path | Content |
|---|---|
| `introns/` | Python package, one module per step (see below) |
| `pipelines/` | STAR index build and read alignment for snapTotal-seq and bulk RNA-seq |
| `references/` | Genome sequences and annotations: `dd_chrFL_2024` (snapTotal-seq), `dd_chrP4FL_240416` (Cell Ranger and bulk), reference 7 and the Rosengarten et al. 2017 noncoding loci |
| `data/snaptotal_cell_qc.tsv` | Quality measures of the 332 sequenced snapTotal-seq cells |
| `data/gse90829_libraries.tsv` | The 23 GSE90829 libraries with hour and biological series |
| `data/ax4_atlas_cells.tsv.gz` | Cell names, hour and reporter tag of the AX4 cell atlas (Katoh-Kurasawa et al. 2026) |

## Inputs

Large inputs are not in the repository. Put them under `inputs/` or point the environment
variables to them:

| Variable | Default | Content |
|---|---|---|
| `SNAP_FASTQ` | `inputs/snaptotal_fastq` | snapTotal-seq reads, `<cell>_1.fq.gz` and `<cell>_2.fq.gz` (GEO) |
| `SNAP_BAMS` | `inputs/snaptotal` | Output of `pipelines/align_snaptotal.sh`, one folder per cell |
| `AX4_BAMS` | `inputs/ax4` | Cell Ranger 7.2.0 output per hour, `<hour>hr/possorted_genome_bam.bam` |
| `INTRONS_RESULTS` | `results` | Where every step writes |

The poly(A) BAMs come from running `cellranger count` (7.2.0) on the GSE305468 reads with a
reference made by `cellranger mkref` from `references/dd_chrP4FL_240416.{fa,gtf}.gz`.
The bulk FASTQs are the GSE90829 runs listed in `data/gse90829_libraries.tsv`.

## Running the analysis

```bash
# Alignment
bash pipelines/build_star_indexes.sh indexes
bash pipelines/align_snaptotal.sh <cell> inputs/snaptotal_fastq indexes/snaptotal inputs/snaptotal  # each cell
bash pipelines/align_bulk.sh <run> <fastq_dir> indexes/bulk results/gse90829                       # each library

# Cells and genes
python -m introns.cell_qc            # 149 cells at 0 h, 164 at 16 h
python -m introns.gene_table         # 7,785 structurally eligible genes

# Counting
python -m introns.count_all --jobs 12        # 0 h and 16 h, all three methods
python -m introns.junctions run --jobs 14    # U and S at each junction, six poly(A) hours
python -m introns.timecourse run --jobs 12   # all 23 bulk libraries

# Summaries
python -m introns.summarize
python -m introns.depth
python -m introns.depth_pairs
python -m introns.junction_analysis
python -m introns.timecourse summarize
python -m introns.replicates
python -m introns.replicate_depth
python -m introns.replicate_lengths
python -m introns.tag_depth

# Statistics, figures and Table 1
python -m introns.significance
python -m introns.significance --only S1share --output results/significance_s1share
python -m introns.shared_genes
python -m introns.figures --refresh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python -m introns.velocity --n 100 --jobs 6

# GEO package for the snapTotal-seq data
python -m introns.geo
```

The count tables take about 2 GB. `significance`, `replicate_lengths` and `velocity` resample
and are the slowest steps after counting.

## Where each result comes from

| Result | Steps |
|---|---|
| Figure 1, intronic fraction | `summarize`, `depth`, `significance` |
| Figure 2, genes with intronic reads | `summarize`, `depth`, `significance` |
| Figure 3, intron length | `summarize`, `depth_pairs`, `replicate_lengths`, `tag_depth`, `significance` |
| Figure 4, gene length | as Figure 3 |
| Figure 5, U/S over development | `junctions`, `junction_analysis`, `timecourse`, `significance` |
| Figure 6, intron position | `junctions`, `significance` |
| Figure S1, all time points | `timecourse`, `significance` (both runs) |
| Table 1, RNA velocity | `replicates`, `velocity` |
| Same genes at 0 h and 16 h (Results, development) | `summarize`, `junctions`, `timecourse`, `shared_genes` |

`figures` draws Figures 1–6 and S1 into `results/figures/`.

Changes between 0 h and 16 h and trends over development are tested across biological
replicates (three tagged poly(A) cultures, two snapTotal-seq plates per hour, two bulk series),
not across genes. Comparisons with two or fewer replicates per hour are shown but not tested.

## Gene set

Genes are protein-coding genes of reference 7 whose model in `dd_chrFL_2024` has one
transcript on chromosomes 1–6, at least one intron, and the same structure in the Cell Ranger
annotation (7,785 genes). The 96 of them that overlap, on either strand, one of the
Rosengarten et al. 2017 antisense or noncoding RNAs are left out of every analysis
(`introns/antisense.py`), which leaves 7,689 genes. All other annotated genes still compete
for reads during counting.

## License

MIT. See `LICENSE`.
