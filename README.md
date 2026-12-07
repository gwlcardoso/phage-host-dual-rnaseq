# Scripts for dual RNA-seq of P. aeruginosa PA14 infected with phages ZC01 and ZC03

## Overview

This repository contains a curated collection of scripts developed and used in a study of time-resolved dual RNA-seq analysis of bacteriophage–host interactions. Rather than a fully automated pipeline, this repository provides modular scripts that support each stage of transcriptomic data processing and analysis.
These scripts were designed to investigate gene expression dynamics during phage infection, enabling the characterization of both host responses and phage-driven transcriptional reprogramming.

## Scope and Philosophy

This repository is intended to:
- Provide transparent access to the analytical procedures used in the study
- Enable reproducibility of key results
- Allow flexible adaptation to different experimental designs

The workflow is not fully automated, and some steps require manual execution and parameter tuning depending on the dataset.

## Key features

- Dual RNA-seq processing for phage–host systems
- Time-series analysis of infection dynamics
- Support for paired-end Illumina data
- Integration of quality control, alignment, and statistical analysis
- Reproducible: input/output paths are given on the command line, and parameters are set in one place at the top of each script

## Analysis Structure

1. Quality Control: Raw read assessment (FastQC and summary reports with MultiQC)
2. Preprocessing: Adapter and low-quality trimming (Cutadapt and fastp)
3. Alignment: Mapping reads to concatenated host and phage reference genomes (Bowtie2)
4. Post-processing: SAM/BAM manipulation (Samtools)
5. Quantification: Gene-level read counting (featureCounts)
6. Temporal Expression Analysis of Phage Genes: Identification and characterization of phage gene expression dynamics across infection time points (k-means clustering, R)
7. Differential Expression Analysis: Statistical analysis (DESeq2)
8. Functional Analysis: Gene set enrichment analysis of KEGG pathways and GO biological processes (fgsea)

## Repository contents

| Script | Analysis steps | Main tools |
|---|---|---|
| `1.qc_trimming.sh` | 1–2. Raw read QC, adapter/index removal, quality trimming, read re-pairing, final QC | FastQC, MultiQC, cutadapt, fastp, BBMap |
| `2.mapping.sh` | 3–4. Bowtie2 index of host + phage genomes (optional), mapping, sorted and indexed BAM | Bowtie2, SAMtools |
| `3.gene_counting.sh` | 5. Host and phage gene counts, one featureCounts table per sample | featureCounts |
| `4.counts_processing.R` | 5. Combines the per-sample tables into the count tables used for DESeq2 (host) and temporal clustering (phage) | R |
| `5.phage_temporal_modules.R` | 6. Temporal expression modules of phage genes (k-means) and genome maps | R (ggplot2) |
| `6.host_DESeq2.R` | 7. Host differential expression per time point, shared PCA | DESeq2, ashr |
| `7.host_DEG_summary_plot.py` | 7. Number of host DEGs per time point | Python (matplotlib) |
| `8.host_GSEA.R` | 8. Gene set enrichment analysis (KEGG, GO biological processes) | fgsea |
| `9.GSEA_heatmaps.R` | 8. Heatmaps of enrichment scores | R (ggplot2) |

### Figures and tables of the manuscript

| Item | Script | Output |
|---|---|---|
| Fig. 2 | `5.phage_temporal_modules.R` | `figures_integrated/Figure2_MAIN_temporal_programs_genome_maps.*` |
| Fig. 3A | `6.host_DESeq2.R` | `QC_shared_all_times/PCA_shared_all_times.*` |
| Fig. 3B/C | `7.host_DEG_summary_plot.py` | `Fig3BC_DEG_summary.*` |
| Fig. 4A/B | `8.host_GSEA.R` → `9.GSEA_heatmaps.R` | `Fig4/Fig4AB_GSEA.*` |
| Fig. S2 | `6.host_DESeq2.R` | `ZC01/`, `ZC03/Volcano_timecourse.*` |
| Tables S5/S6 | `5.phage_temporal_modules.R` | `genome_maps_compact/ZC01_genome_temporal_modules.csv`, `ZC03_…` |
| Tables S7/S8 | `6.host_DESeq2.R` | `ZC01/`, `ZC03/T*_vs_T0_all_genes.tsv` |

## Requirements

- Bash ≥ 4
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/), [MultiQC](https://multiqc.info/), [cutadapt](https://cutadapt.readthedocs.io/), [fastp](https://github.com/OpenGene/fastp), [BBMap](https://sourceforge.net/projects/bbmap/) (`repair.sh`), [Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/), [SAMtools](https://www.htslib.org/) and [Subread](https://subread.sourceforge.net/) (`featureCounts` ≥ 2.0.2)
- R ≥ 4.3 with the Bioconductor packages DESeq2 and fgsea, and the CRAN packages ashr, ggplot2 (≥ 3.5.0), ggrepel, ggnewscale, patchwork, pheatmap, scales, svglite, dplyr and readr
- Python ≥ 3.8 with numpy, pandas and matplotlib

All tools are available from Bioconda and conda-forge, for example:

```bash
conda create -n phi_rnaseq -c conda-forge -c bioconda \
    fastqc multiqc cutadapt fastp bbmap bowtie2 samtools "subread>=2.0.2" \
    r-base bioconductor-deseq2 bioconductor-fgsea r-ashr "r-ggplot2>=3.5" r-ggrepel \
    r-ggnewscale r-patchwork r-pheatmap r-scales r-svglite r-dplyr r-readr \
    numpy pandas matplotlib
conda activate phi_rnaseq
```

## Usage

There is no single command to run the full analysis. Instead, scripts should be executed step-by-step following the logical order of the workflow. Input and output paths are given as arguments; run any script with `-h` to see all options.

Example for the PA14 + phage ZC03 dataset:

```bash
# 1. QC and trimming
./1.qc_trimming.sh \
    -i data/ZC03 \
    -o results/ZC03/2.filtered \
    -t 8

# 2. Mapping to the concatenated host + phage reference
#    (-r builds the index from the genomes; omit -r to reuse an existing index)
./2.mapping.sh \
    -i results/ZC03/2.filtered/06_fastp_pe \
    -x results/ZC03/index/PA14_ZC03 \
    -r genomes/PA14_NC_008463.fasta -r genomes/ZC03.fasta \
    -o results/ZC03/3.mapping \
    -t 8

# 3. Gene counting (host and phage annotations)
./3.gene_counting.sh \
    -b results/ZC03/3.mapping \
    -H genomes/PA14_NC_008463.gff \
    -P genomes/ZC03_consensus.gff \
    -o results/ZC03/4.gene_counts \
    -s 0 -t 8

# 4. Count tables: host (all samples) for DESeq2; phage (gene length, 0 min removed) for temporal clustering
Rscript 4.counts_processing.R results/ZC03/4.gene_counts/host  results/inputs/PA14_ZC03_counts.tsv
Rscript 4.counts_processing.R results/ZC03/4.gene_counts/phage results/inputs/ZC03_counts.tsv --phage
```

Steps 1–4 are run separately for each phage–host combination (PA14 + ZC01, PA14 + ZC03). Steps 5–9 analyse both phages together:

```bash
# 5. Phage temporal modules and genome maps (Fig. 2, Tables S5/S6)
Rscript 5.phage_temporal_modules.R results/inputs genomes/Phold_annot results/5.phage_temporal

# 6. Host differential expression (Fig. 3A, Tables S7/S8)
#    results/inputs also holds PA14_ZC01_info.csv, PA14_ZC03_info.csv and PA14_annotation_crosswalk.tsv
Rscript 6.host_DESeq2.R results/inputs results/6.DESeq2

# 7. Number of host DEGs per time point (Fig. 3B/C)
python 7.host_DEG_summary_plot.py results/6.DESeq2 --output-dir results/7.Fig3BC

# 8. Gene set enrichment analysis
Rscript 8.host_GSEA.R results/6.DESeq2 annotation results/8.GSEA

# 9. Enrichment heatmaps (Fig. 4)
Rscript 9.GSEA_heatmaps.R results/8.GSEA results/9.Fig4
```

### Changing parameters

Parameters are defined at the top of each script. They can be edited there, or overridden for a single run with environment variables:

```bash
QUAL=30 MINLEN=40 ./1.qc_trimming.sh -i data/ZC03 -o results/ZC03/2.filtered
THREADS=16 ./2.mapping.sh -i reads -x index/PA14_ZC03 -o mapping
PHAGE_ATTRIBUTE=locus_tag ./3.gene_counting.sh -b mapping -P phage.gff -o counts
```

### Input files

- **Raw reads:** paired FASTQ files named `<phage>_T<time>_rep<replicate>_R1.fastq.gz` / `…_R2.fastq.gz`, e.g. `ZC01_T15_rep2_R1.fastq.gz` (15 min, replicate 2). The sample name (`ZC01_T15_rep2`) is kept through all steps, and the time point and replicate are read from it. Other file endings can be set with `R1_SUFFIX` / `R2_SUFFIX`.
- **Reference genomes:** host and phage FASTA files, given with repeated `-r` options (concatenated by `2.mapping.sh` before indexing), or an existing Bowtie2 index of the concatenated genomes (`-x` only). Sequence names must be unique across genomes.
- **Sample sheets** (`PA14_ZC01_info.csv`, `PA14_ZC03_info.csv`): one row per sample, first column with the sample name used in the count table (e.g. `ZC01_T15_rep2`) and a `group` column (`T0`, `T5`, `T15`, …). A `replicate` column (1–3) is optional: without it, the replicate is read from the name (`_rep2`).
- **Host annotation crosswalk** (`PA14_annotation_crosswalk.tsv`): columns `locus_tag` (current RefSeq tag, as in the counts), `old_locus_tag` (PA14_xxxxx), `gene_name` and `product`.
- **Functional annotation** (`PA14_KEGG.csv`, `PA14_GO.csv`): PA14 KEGG pathway and GO annotations exported from the [Pseudomonas Genome Database](https://www.pseudomonas.com), one gene and one term per row.
- **Phage annotation for the genome maps:** Phold GenBank files, `NC_052965.1_phold/NC_052965.1.gbk` (ZC01) and `NC_048638.1_phold/NC_048638.1.gbk` (ZC03).
- **Annotations for counting:** one GFF3/GTF file for the host and one for the phage. Sequence names in each annotation must match the FASTA headers (e.g. `NC_008463.1`), otherwise features get zero counts. Host and phage annotations use different ID fields, so `3.gene_counting.sh` counts each genome separately (host: `CDS`/`locus_tag`; phage: `CDS`/`ID`; change with `HOST_ATTRIBUTE`, `PHAGE_ATTRIBUTE`, `HOST_FEATURE`, `PHAGE_FEATURE`).

## Outputs

```
2.filtered/                         (1.qc_trimming.sh)
├── 06_fastp_pe/                    final reads: <sample>_R1_fastp.fq.gz, <sample>_R2_fastp.fq.gz
├── intermediate/                   intermediate reads (deleted with -c)
├── qc/                             FastQC + MultiQC of raw and final reads
└── logs/                           tool logs, cutadapt and fastp reports

3.mapping/                          (2.mapping.sh)
├── <sample>.sorted.bam (+ .bai)    sorted, indexed alignments
└── <sample>_bowtie2.log            Bowtie2 alignment summary

4.gene_counts/                      (3.gene_counting.sh)
├── host/
│   ├── <sample>.tsv (+ .summary)   featureCounts output per sample (read pairs)
│   └── logs/
└── phage/
    ├── <sample>.tsv (+ .summary)
    └── logs/

PA14_<phage>_counts.tsv             (4.counts_processing.R) host gene × sample counts, all samples
<phage>_counts.tsv                  (4.counts_processing.R --phage) phage gene, length × infected samples
```

Steps 5–9 write their outputs to the folder given on the command line; the files used in the manuscript are listed in [Figures and tables of the manuscript](#figures-and-tables-of-the-manuscript). Each R script also records its parameters, input checksums and `sessionInfo()`.

## Parameters used in the study

| Step | Tool | Parameters |
|---|---|---|
| R1 index/adapter removal | cutadapt | `-a CCCTGCNNNNNNNNNNAGATCGGAAGAGC -q 20 -m 36` |
| R1 trimming | fastp | `--adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --trim_poly_g -q 20 -l 36` |
| R2 trimming | fastp | `--adapter_sequence AGATCGGAAGAGC --trim_poly_g -q 20 -l 36` |
| R2 5' trimming | fastp | `--trim_front1 16 --trim_poly_g -q 20 -l 36` |
| Re-pairing | BBMap repair.sh | `tossbrokenreads=t` |
| Final paired-end filtering | fastp | `-x -q 20 -l 36` |
| Mapping | Bowtie2 | `--very-sensitive-local` (concatenated host + phage reference) |
| Host gene counts | featureCounts | `-p --countReadPairs -s 0 -t CDS -g locus_tag` |
| Phage gene counts | featureCounts | `-p --countReadPairs -s 0 -t CDS -g ID` |
| Phage temporal modules | R `kmeans` | TPM, ≥ 10 counts in ≥ 2 samples, replicate means scaled to each gene's maximum; k = 3, 100 starts |
| Host differential expression | DESeq2 | genes with ≥ 10 counts in ≥ 3 samples; `~ replicate + group`; Wald test vs 0 min; ashr shrinkage; DEG: padj ≤ 0.05 and \|log2FC\| ≥ 1.5 |
| Host PCA | DESeq2 | both time courses, `~ experiment + state`; variance-stabilizing transformation; 500 most variable genes |
| Enrichment | fgsea (`fgseaMultilevel`) | genes ranked by Wald statistic; 10–500 genes per set; `scoreType = "std"`, `eps = 0`, `nPermSimple = 1,000,000`; BH FDR < 0.05 |

Notes:
- `fastp -q` is a read-level filter (a read is discarded when more than 40 % of its bases are below the given quality); base-level 3' quality trimming of R1 is done by cutadapt.
- In paired-end mode, fastp also trims adapters detected from read-pair overlap, and enables poly-G trimming automatically for NextSeq/NovaSeq data.
- Bacterial genes often overlap within operons. By default featureCounts does not count read pairs overlapping more than one gene (reported as `Unassigned_Ambiguity` in the `.summary` files).

## Citation

If you use these scripts, please cite the associated publication (reference to be added upon publication) and the tools used:

- Andrews S. (2010). FastQC: a quality control tool for high throughput sequence data.
- Ewels P. *et al.* (2016). MultiQC. *Bioinformatics* 32:3047–3048.
- Martin M. (2011). Cutadapt. *EMBnet.journal* 17:10–12.
- Chen S. *et al.* (2018). fastp. *Bioinformatics* 34:i884–i890.
- Bushnell B. BBMap. sourceforge.net/projects/bbmap
- Langmead B. & Salzberg S.L. (2012). Bowtie2. *Nature Methods* 9:357–359.
- Danecek P. *et al.* (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008.
- Liao Y. *et al.* (2014). featureCounts. *Bioinformatics* 30:923–930.
- Love M.I., Huber W. & Anders S. (2014). DESeq2. *Genome Biology* 15:550.
- Stephens M. (2017). False discovery rates: a new deal (ashr). *Biostatistics* 18:275–294.
- Korotkevich G. *et al.* (2021). Fast gene set enrichment analysis (fgsea). *bioRxiv* 060012.
- Bouras G. *et al.* (2026). Protein structure-informed bacteriophage genome annotation with Phold. *Nucleic Acids Research* 54:gkaf1448.

## Author

Guilherme Wenceslau

Bioinformatician – University of São Paulo (USP)
