# RNA-seq Analysis — *Toxoplasma gondii* Infection in Mouse Blood

**Author:** Guillermo Marín García  
**Course:** RNA-seq Analysis, University of Bern  
**Dataset:** GEO GSE119855 (Singhania et al., 2019)

---

## Project Overview
This repository contains the scripts used to process and analyze RNA-seq data from blood samples of *Mus musculus* under *Toxoplasma gondii* infection.  

The dataset includes:
- **Genotypes:** Wild-type (WT) and interferon receptor double knockout (DKO; *Ifnar1−/− Ifngr1−/−*)
- **Conditions:** Infected (*Case*) and uninfected (*Control*)
- **Sequencing:** Paired-end Illumina HiSeq 4000

The analysis follows a standard bulk RNA-seq workflow from raw FASTQ files to differential expression and GO enrichment.

---

## Key Results

- **Data quality:** 36.5–67.2 M read pairs per sample after trimming, 89.9–97.8% alignment to GRCm39 (HISAT2) and 51.7–66.6% of reads assigned to genes (featureCounts).
- **Sample structure:** infection is the main source of variation (PC1, 72%) and genotype the second (PC2, 20%); replicates cluster tightly with no outliers.
- **Differential expression:** the genotype × infection model found **5,094 genes** (padj < 0.05) whose response to infection differs between DKO and WT mice: 2,988 with a stronger and 2,106 with a weaker response in DKO.
- **Biology:** genes with a weaker response in DKO are enriched in interferon-mediated and innate immune processes (response to IFN-β, response to type II interferon, defense response to virus); genes with a stronger response are enriched in myeloid cell differentiation, cell migration and blood coagulation.
- **Example genes:** *Tlr11* (sensing of *T. gondii* profilin, log2FC −7.40), *Cxcl10* (IFN-γ–inducible chemokine, −6.33) and *Tnfsf9* (4-1BBL, T-cell co-stimulation, −2.34) are strongly induced by infection in WT mice but not in DKO mice.

| PCA | GO enrichment |
|---|---|
| ![PCA](figures/pca.png) | ![GO enrichment](figures/go_enrichment.png) |

![Volcano plot and expression of selected genes](figures/volcano_and_genes.png)

*Volcano plot of the interaction contrast and normalized counts of Tnfsf9, Cxcl10 and Tlr11 in the four groups.*

---

## Sample Information

| Sample ID     | Genotype | Condition |
|---------------|----------|-----------|
| SRR7821949    | WT       | Case      |
| SRR7821950    | WT       | Case      |
| SRR7821951    | WT       | Case      |
| SRR7821952    | WT       | Case      |
| SRR7821953    | WT       | Case      |
| SRR7821968    | WT       | Control   |
| SRR7821969    | WT       | Control   |
| SRR7821970    | WT       | Control   |
| SRR7821954    | DKO      | Case      |
| SRR7821955    | DKO      | Case      |
| SRR7821956    | DKO      | Case      |
| SRR7821957    | DKO      | Case      |
| SRR7821971    | DKO      | Control   |
| SRR7821972    | DKO      | Control   |
| SRR7821973    | DKO      | Control   |

---

## Workflow Summary
1. **Quality control of raw reads** — FastQC  
2. **Trimming and filtering** — fastp  
3. **Post-trim QC aggregation** — MultiQC  
4. **Genome indexing and alignment** — HISAT2  
5. **BAM processing** — Samtools  
6. **Read quantification** — featureCounts  
7. **Differential expression analysis** — DESeq2  
8. **GO enrichment** — clusterProfiler  

All steps are implemented through Bash scripts and an R script for downstream analysis.

---

## Repository Structure

```text
.
├── scripts/ # All analysis scripts (Bash + R)
│ ├── 01_fastqc_raw.sh
│ ├── 02_fastp.sh
│ ├── 03_fastqc_fastp.sh
│ ├── 04_multiqc_fastp.sh
│ ├── 05_multiqc_raw_vs_fastp.sh
│ ├── 06_hisat2_index.sh
│ ├── 07_hisat2_mapping.sh
│ ├── 08_featurecounts.sh
│ ├── 09_final_multiqc.sh
│ └── 10_DESeq2_analysis.R
├── README.md # Project documentation
└── .gitignore # Excludes large/unnecessary files
```

---

## How to Run the Workflow

The Bash scripts are SLURM jobs written for the IBU cluster of the University of Bern (Apptainer containers). Paths such as `WORKDIR=/data/users/...` and the `--mail-user` address must be adapted before running them elsewhere. Array jobs detect the samples automatically.

Each step is submitted to the cluster in order:

```bash
sbatch scripts/01_fastqc_raw.sh
sbatch scripts/02_fastp.sh
sbatch scripts/03_fastqc_fastp.sh
sbatch scripts/04_multiqc_fastp.sh
sbatch scripts/05_multiqc_raw_vs_fastp.sh
sbatch scripts/06_hisat2_index.sh
sbatch scripts/07_hisat2_mapping.sh
sbatch scripts/08_featurecounts.sh
sbatch scripts/09_final_multiqc.sh
```

### Differential expression and GO enrichment (R)

The R script fits a DESeq2 model with genotype, infection and their interaction (`~ genotype * infection`), then runs GO enrichment with clusterProfiler. It takes the folder with the featureCounts matrix (`counts_deseq*`) and the metadata table (`sample_metadata*`) as argument, and writes PCA, volcano, gene count and GO plots plus CSV tables to the same folder:

```bash
Rscript scripts/10_DESeq2_analysis.R path/to/results_dir
```

## Software Versions

- FastQC v0.12.1
- fastp v0.24.1
- MultiQC v1.19
- HISAT2 v2.2.1
- Samtools v1.20
- Subread/featureCounts v2.0.6
- R v4.3.2
- DESeq2 v1.42.1
- clusterProfiler v4.10.1
