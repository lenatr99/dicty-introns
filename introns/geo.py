"""GEO submission package for the snapTotal-seq cells: processed matrices and metadata sheets."""

import argparse
import csv
import glob
import gzip
import hashlib
from pathlib import Path

import pandas as pd
from .antisense import dropped_genes
from .config import HARMONIZED_RUN, RESULTS, SNAP_BAMS, SNAP_FASTQ



FILL = 'TO FILL'


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def star_reads(cell):
    """Input and uniquely mapped reads from the STAR log of one cell."""
    log = SNAP_BAMS / cell / 'star.Log.final.out'
    values = {k.strip(): v for k, v in (line.split('|') for line in log.read_text().splitlines() if '|' in line)}
    get = lambda key: int(values[key].strip())
    return get('Number of input reads'), get('Uniquely mapped reads number')


def write_tsv(path, rows, header=None):
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        if header:
            w.writerow(header)
        w.writerows(rows)


def cells_and_matrices():
    exon, intron, cells = {}, {}, []
    for hour in ('00', '16'):
        for d in sorted(glob.glob(str(HARMONIZED_RUN / f'snap_{hour}_Dicty*'))):
            name = Path(d).name[len(f'snap_{hour}_'):]
            t = pd.read_csv(Path(d) / 'genes.tsv', sep='\t', index_col='gene_id')
            exon[name], intron[name] = t['exon'], t['intron']
            plate = name.split('_')[2]
            cells.append(dict(cell=name, hour=int(hour), plate=plate, barcode=name.split('_')[3],
                              exon_units=int(t['exon'].sum()), intron_units=int(t['intron'].sum())))
    return pd.DataFrame(exon), pd.DataFrame(intron), pd.DataFrame(cells)


def main():

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', type=Path, default=RESULTS / 'geo')
    args = ap.parse_args()
    out = args.output
    (out / 'processed').mkdir(parents=True, exist_ok=True)
    (out / 'metadata').mkdir(exist_ok=True)

    exon, intron, cells = cells_and_matrices()
    cells['input_reads'], cells['uniquely_mapped'] = zip(*map(star_reads, cells.cell))
    cells['unique_pct'] = (100 * cells.uniquely_mapped / cells.input_reads).round(2)
    drop = dropped_genes()
    genes = pd.DataFrame(index=exon.index)
    genes['in_analysis'] = ~genes.index.isin(drop)
    genes['overlaps_rosengarten_antisense_rna'] = genes.index.isin(drop)

    processed = {}
    for hour in (0, 16):
        ids = cells.loc[cells.hour == hour, 'cell']
        for kind, m in (('exon', exon), ('intron', intron)):
            name = f'snapTotal_{hour:02d}h_{kind}_units.tsv.gz'
            with gzip.open(out / 'processed' / name, 'wt') as fh:
                m[ids].to_csv(fh, sep='\t')
            processed[name] = f'{kind.capitalize()} units per gene (rows) and cell (columns), {hour} h'
    cells.to_csv(out / 'processed' / 'snapTotal_cells.tsv', sep='\t', index=False)
    genes.to_csv(out / 'processed' / 'snapTotal_genes.tsv', sep='\t')
    processed['snapTotal_cells.tsv'] = 'Retained cells: hour, plate, barcode, reads, uniquely mapped reads, exon and intron units'
    processed['snapTotal_genes.tsv'] = 'Genes in the matrices; in_analysis = False for the 96 genes overlapping a Rosengarten 2017 antisense RNA'

    write_tsv(out / 'metadata' / '1_STUDY.tsv', [
        ['title', 'Single-cell total RNA sequencing (snapTotal-seq) of growing and developing Dictyostelium discoideum cells'],
        ['summary', 'We profiled single D. discoideum AX4 cells by snapTotal-seq, which captures total RNA with random primers, '
                    'to measure unspliced intronic RNA. Cells were collected at 0 h (vegetative) and 16 h (slug) of development. '
                    'Introns were scarce in the transcriptome, which we confirmed with published scRNA-seq and bulk RNA-seq data.'],
        ['overall design', 'Two plates of single cells at 0 h (P2, P3) and two at 16 h (P1, P3); 149 and 164 cells passed quality control. '
                           'Each cell has a read 1 FASTQ (cDNA) and a read 2 FASTQ (cell barcode and UMI).'],
        ['contributor', 'Trnovec, L'], ['contributor', 'Katoh-Kurasawa, M'], ['contributor', 'Luo, J'], ['contributor', 'Niu, M'],
        ['contributor', 'Zong, C'], ['contributor', 'Zupan, B'], ['contributor', 'Shaulsky, G'],
        ['supplementary file', '; '.join(processed)],
    ])
    samples = []
    for (hour, plate), group in cells.groupby(['hour', 'plate']):
        samples.append([f'snapTotal_{hour:02d}h_{plate}', f'D. discoideum AX4, {hour} h, plate {plate}, snapTotal-seq',
                        'AX4', 'Dictyostelium discoideum', 'whole cells', f'{hour} h of development',
                        'vegetative cells' if hour == 0 else 'slug', 'total RNA', len(group),
                        f'snapTotal_{hour:02d}h_exon_units.tsv.gz; snapTotal_{hour:02d}h_intron_units.tsv.gz',
                        f'{len(group) * 2} FASTQ files (read 1 and read 2 of each cell; see 6_RAW_FILES.tsv)'])
    write_tsv(out / 'metadata' / '2_SAMPLES.tsv', samples,
              ['library name', 'title', 'strain', 'organism', 'cell type', 'time', 'developmental stage', 'molecule',
               'cells', 'processed data file', 'raw file'])
    write_tsv(out / 'metadata' / '3_PROTOCOLS.tsv', [
        ['growth protocol', f'{FILL} (cell growth)'],
        ['treatment protocol', f'{FILL} (development and collection at 0 h and 16 h)'],
        ['extract protocol', f'{FILL} (single-cell sorting into plates)'],
        ['library construction protocol', f'{FILL} (snapTotal-seq, Niu et al. 2024 Nat Commun 15:5941)'],
        ['library strategy', 'RNA-Seq'],
    ])
    write_tsv(out / 'metadata' / '4_DATA_PROCESSING.tsv', [[x] for x in [
        'Adapters were trimmed with Cutadapt 3.4. Read 2 carries the cell barcode and the 5-base UMI.',
        'Read 1 was aligned with STAR 2.7.11b (two-pass) to D. discoideum reference dd_chrFL_2024 (sequence and annotation are archived with the code), up to 5 mismatches and 5% of the aligned length, introns 5-5,000 bases; only reads with MAPQ 255 (unique) were kept.',
        'Units are all reads of one cell with the same gene and UMI. A unit is intronic if any aligned base lies in an intron, exonic if all aligned bases are in exons; units overlapping a second gene on either strand, or both inside and skipping the same intron, were removed.',
        'Cells more than three scaled MADs from their plate in nuclear exon UMIs, genes detected or mitochondrial percentage were removed (149 of 158 cells kept at 0 h, 164 of 174 at 16 h).',
        'Genome_build: dd_chrFL_2024 (D. discoideum AX4 chromosomes 1-6 with dictyBase gene models)',
        'Supplementary_files_format_and_content: tab-separated gene x cell matrices of exon and intron units (gzip), cell and gene tables',
        'Code: https://github.com/lenatr99/dicty-introns (archived on Zenodo, DOI TO FILL)',
    ]])
    write_tsv(out / 'metadata' / '5_PROCESSED_FILES.tsv',
              [[n, 'tsv' if n.endswith('.tsv') else 'tsv.gz', md5(out / 'processed' / n), d] for n, d in processed.items()],
              ['file name', 'file type', 'file checksum (MD5)', 'description'])

    raw, pairs = [], []
    for _, c in cells.iterrows():
        names = [f"{c.cell}_{r}.fq.gz" for r in (1, 2)]
        for n in names:
            path = SNAP_FASTQ / n
            raw.append([n, 'fastq', md5(path) if path.exists() else f'{FILL} (file missing)', 'paired-end',
                        f'Illumina ({FILL}: instrument model)'])
        pairs.append(names)
    write_tsv(out / 'metadata' / '6_RAW_FILES.tsv', raw,
              ['file name', 'file type', 'file checksum (MD5)', 'single or paired-end', 'instrument model'])
    write_tsv(out / 'metadata' / '7_PAIRED_END.tsv', pairs, ['file name 1', 'file name 2'])
    n0 = int((cells.hour == 0).sum())
    print(f'Wrote {out}: {len(cells)} cells ({n0} at 0 h, {len(cells) - n0} at 16 h), {len(genes)} genes')


if __name__ == '__main__':
    main()
