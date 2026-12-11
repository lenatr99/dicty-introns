# Unspliced RNA is scarce in the *Dictyostelium discoideum* transcriptome

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25085409.svg)](https://doi.org/10.5281/zenodo.25085409)

Analysis code for:

> Trnovec L, Katoh-Kurasawa M, Luo J, Niu M, Zong C, Zupan B, Shaulsky G.
> Unspliced RNA is scarce in the *Dictyostelium discoideum* transcriptome. *In preparation* (2026).

The code takes sequencing reads from three methods, counts spliced and unspliced molecules at
every annotated intron, and produces every number, figure and table in the paper.

## Overview

RNA velocity infers where a cell is heading from the ratio of unspliced to spliced mRNA. We
measured that ratio in *D. discoideum*, where 69% of genes contain short, A+T-rich introns,
using three sequencing methods:

| Data | Cells or libraries | Time points | Source |
|---|---|---|---|
| snapTotal-seq (single-cell total RNA, random primers) | 149 cells at 0 h, 164 at 16 h | 0, 16 h | This study, GEO accession to be added |
| scRNA-seq (10x Genomics, oligo(dT)) | 6,626 cells at 0 h, 11,827 at 16 h; three tagged replicate cultures | 0–20 h, every 4 h | Katoh-Kurasawa et al. 2026, [GSE305468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305468) |
| Bulk RNA-seq (rRNA-depleted, random primers) | 23 libraries, two series | 0–24 h, every 2 h | Rosengarten et al. 2017, [GSE90829](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90829) |

Main results reproduced by this repository:

- Intron-containing units are only 0.59%–1.33% of informative units in all three methods
  (Figure 1), although intronic reads are found in 40%–97% of expressed genes (Figure 2).
- Introns with unspliced reads are 8%–18% longer than expression-matched introns without them
  (Figure 3) and sit in genes 14%–26% shorter (Figure 4).
- The unspliced fraction rises during development (Figures 1 and 5), also within the genes
  expressed at both 0 and 16 h.
- Terminal introns are less often unspliced than second introns (Figure 6).
- RNA velocity carries little developmental information in these data (Table 1).

## Repository layout

```
introns/      Python package, one module per analysis step (python -m introns.<step>)
pipelines/    STAR index build and read alignment for snapTotal-seq and bulk RNA-seq
references/   genome sequences and annotations used for alignment and counting
data/         small tables: snapTotal-seq cell quality metrics, GSE90829 library list,
              cell names, hours and replicate tags of the scRNA-seq atlas
```

## System requirements

- **Operating system:** tested on macOS (Apple silicon) and Linux.
- **Software:** conda. All packages and versions are pinned in `environment.yml`
  (Python 3.10.18, NumPy 1.26.4, pandas 2.3.3, SciPy 1.15.3, pysam 0.23.3, scVelo 0.3.3,
  STAR 2.7.11b, samtools 1.22.1, Cutadapt 5.1). Cell Ranger 7.2.0 is needed only to realign the
  scRNA-seq reads.
- **Hardware:** the counting steps run in parallel (`--jobs 12` to `14`), so a multi-core
  workstation or server is recommended. The count tables take about 2 GB of disk. Every step after
  counting runs on a laptop.

## Installation

```bash
git clone https://github.com/lenatr99/dicty-introns.git
cd dicty-introns
conda env create -f environment.yml
conda activate dicty-introns
```

Run every command from the repository root.

## Input data

The reads are not stored in the repository. Download them from GEO and SRA, then put them under
`inputs/` or set the environment variables below.

| Variable | Default | Content |
|---|---|---|
| `SNAP_FASTQ` | `inputs/snaptotal_fastq` | snapTotal-seq reads, `<cell>_1.fq.gz` and `<cell>_2.fq.gz` |
| `SNAP_BAMS` | `inputs/snaptotal` | snapTotal-seq alignments from `pipelines/align_snaptotal.sh`, one folder per cell |
| `AX4_BAMS` | `inputs/ax4` | Cell Ranger output per time point, `<hour>hr/possorted_genome_bam.bam` |
| `INTRONS_RESULTS` | `results` | Output folder of every step |

The scRNA-seq alignments come from `cellranger count` (7.2.0) on the GSE305468 reads, with a
reference built by `cellranger mkref` from `references/dd_chrP4FL_240416.{fa,gtf}.gz`. The bulk
runs are listed in `data/gse90829_libraries.tsv`.

## Reproducing the paper

**1. Align reads**

```bash
bash pipelines/build_star_indexes.sh indexes
bash pipelines/align_snaptotal.sh <cell> inputs/snaptotal_fastq indexes/snaptotal inputs/snaptotal   # each cell
bash pipelines/align_bulk.sh <run> <fastq_dir> indexes/bulk results/gse90829                        # each library
```

**2. Select cells and genes**

```bash
python -m introns.cell_qc       # snapTotal-seq quality control: 149 cells at 0 h, 164 at 16 h
python -m introns.gene_table    # 7,785 intron-containing genes with matching models in both references
```

**3. Count spliced and unspliced units**

```bash
python -m introns.count_all --jobs 12         # 0 h and 16 h, all three methods
python -m introns.junctions run --jobs 14     # unspliced and spliced units at each intron, six scRNA-seq time points
python -m introns.timecourse run --jobs 12    # all 23 bulk libraries
```

**4. Summaries and depth matching**

```bash
python -m introns.summarize
python -m introns.depth
python -m introns.depth_pairs
python -m introns.junction_analysis
python -m introns.timecourse summarize
python -m introns.replicates
python -m introns.replicate_depth
python -m introns.replicate_lengths
python -m introns.tag_depth
```

**5. Statistics, figures and Table 1**

```bash
python -m introns.significance
python -m introns.significance --only S1share --output results/significance_s1share
python -m introns.shared_genes
python -m introns.figures --refresh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python -m introns.velocity --n 100 --jobs 6
```

**6. GEO submission files for the snapTotal-seq data**

```bash
python -m introns.geo
```

Random seeds are fixed in the code, so every step gives the same numbers on every run.
Counting, `significance`, `replicate_lengths` and `velocity` are the slowest steps.

## Where each result comes from

| Result in the paper | Steps | Output |
|---|---|---|
| Figure 1, intronic fraction | `summarize`, `depth`, `significance` | `results/figures/Figure 1.pdf` |
| Figure 2, genes with intronic reads | `summarize`, `depth`, `significance` | `results/figures/Figure 2.pdf` |
| Figure 3, intron length | `summarize`, `depth_pairs`, `replicate_lengths`, `tag_depth`, `significance` | `results/figures/Figure 3.pdf` |
| Figure 4, gene span | as Figure 3 | `results/figures/Figure 4.pdf` |
| Figure 5, unspliced to spliced ratio over development | `junctions`, `junction_analysis`, `timecourse`, `significance` | `results/figures/Figure 5.pdf` |
| Figure 6, intron position | `junctions`, `significance` | `results/figures/Figure 6.pdf` |
| Supplemental Figure S1, all time points | `timecourse`, `significance` (both runs) | `results/figures/Figure S1.pdf` |
| Table 1, RNA velocity | `replicates`, `velocity` | `results/replicates/velocity/` |
| Same genes at 0 h and 16 h (Results) | `summarize`, `junctions`, `timecourse`, `tag_depth`, `shared_genes` | `results/shared_genes/summary.json` |
| P values and confidence intervals | `significance` | `results/significance/significance.json`, `intervals.tsv` |

## Analysis notes

**Units.** In single-cell data a unit is one molecule (all reads sharing a cell barcode, gene and
UMI); in bulk data it is one read pair. Only uniquely mapped primary alignments are used. A unit
is intronic if any of its bases lies in an intron, and exonic if all of them lie in exons.

**Genes.** The 7,785 genes are protein-coding, intron-containing genes on chromosomes 1–6 with a
single transcript and the same structure in both references. All other annotated genes still
compete for reads during counting. As a sensitivity analysis, setting `INTRONS_EXCLUDE_ANTISENSE=1`
before step 5 removes the 96 genes that overlap a long noncoding or antisense RNA of Rosengarten
et al. 2017 on either strand (`introns/antisense.py`); the results are nearly identical.

**Statistics.** Changes between time points are tested across biological replicates: the three
tagged scRNA-seq cultures, two snapTotal-seq plates per time point and two bulk series.
Comparisons with two or fewer replicates per time point are reported but not tested. Confidence
intervals come from resampling genes. Trends over development use Spearman correlation with one
value per time point, with exact or permutation p values.

## Citation

If you use this code, please cite the paper above. Citation metadata are in `CITATION.cff`. The code is archived on Zenodo
(https://doi.org/10.5281/zenodo.25085409; version 1.0.1: https://doi.org/10.5281/zenodo.25086950).

## License

MIT. See [`LICENSE`](LICENSE).
