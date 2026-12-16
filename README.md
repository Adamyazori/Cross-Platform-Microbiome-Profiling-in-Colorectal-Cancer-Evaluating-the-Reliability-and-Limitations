# Cross-Platform Microbiome Profiling in Colorectal Cancer: Evaluating the Reliability and Limitations of RNA-seq-Derived Microbial Signatures

This repository holds the code, processed data and intermediate objects for a cross-platform analysis of the colorectal cancer (CRC) microbiome. Publicly available **16S rRNA amplicon**, **shotgun metagenomic (WGS)** and **bulk RNA-seq** datasets of tumor and normal samples were reprocessed with one pipeline per platform. The results were harmonised at genus level and compared, and the shared signatures were used to build tumor-versus-normal classifiers.

The analysis asks three questions:

1. How much do microbial community profiles of CRC vs. normal samples depend on the sequencing platform (16S, WGS, RNA-seq), the study and the tissue type?
2. Which taxa are differentially abundant in tumors **within each platform**, and which of those signatures are **shared across platforms**?
3. Can a microbial signature classify tumor vs. normal samples, and does a model trained on one platform **transfer** to another?

> **Author:** Seidu Adams, Department of Biochemistry & Molecular Biology, Michigan State University
> **Manuscript:** *[citation to be added on publication]*

---

## Contents

- [Workflow overview](#workflow-overview)
- [Repository structure](#repository-structure)
- [Datasets](#datasets)
- [Step 1: 16S rRNA amplicon processing](#step-1--16s-rrna-amplicon-processing)
- [Step 2: Shotgun metagenomic (WGS) processing](#step-2--shotgun-metagenomic-wgs-processing)
- [Step 3: Bulk RNA-seq microbial read processing](#step-3--bulk-rna-seq-microbial-read-processing)
- [Step 4: Phyloseq objects, filtering and harmonisation](#step-4--phyloseq-objects-filtering-and-harmonisation)
- [Step 5: Cross-platform community analysis](#step-5--cross-platform-community-analysis)
- [Step 6: Composition, shared genera and ANCOM-BC2 figures](#step-6--composition-shared-genera-and-ancom-bc2-figures)
- [Step 7: CoreScore and platform-transfer analysis](#step-7--corescore-and-platform-transfer-analysis)
- [Step 8: Tumor-status prediction models](#step-8--tumor-status-prediction-models)
- [Software requirements](#software-requirements)
- [Reproducing the analysis](#reproducing-the-analysis)
- [Known issues and notes](#known-issues-and-notes)
- [Citation and contact](#citation-and-contact)

---

## Workflow overview

```mermaid
flowchart TD
    A[Public CRC datasets<br/>NCBI SRA / ENA] --> B1[16S amplicon FASTQ]
    A --> B2[WGS FASTQ]
    A --> B3[Bulk RNA-seq FASTQ]

    B1 --> C1[DADA2 per study<br/>filter, denoise, merge, chimera removal]
    C1 --> D1[Merge 13 studies<br/>SILVA v138.1 taxonomy]

    B2 --> C2[Trim Galore]
    B3 --> C3[Trim Galore]
    C2 --> E2[Bowtie2 vs GRCh38<br/>keep non-human reads]
    C3 --> E3[Host-read removal]
    E2 --> F2[Kraken2 + Bracken]
    E3 --> F3[Kraken2 + Bracken]

    D1 --> G[phyloseq objects per platform<br/>ps_16S, ps_wgs, ps_rna]
    F2 --> G
    F3 --> G

    G --> H[Abundance filter + genus agglomeration<br/>merged object ps_all]
    H --> I[Alpha / beta diversity<br/>PERMANOVA, dispersion]
    H --> J[ANCOM-BC2 per platform<br/>shared vs platform-specific genera]
    J --> K[CoreScore: elastic-net classifier<br/>repeated CV + cross-platform transfer]
    H --> L[Prediction models<br/>16S LASSO in R; WGS / RNA-seq logistic in SAS]
```

---

## Repository structure

```
.
├── All_16S_Datasets/                 # 16S amplicon data and processing
│   ├── Codes/
│   │   ├── download.sh               # SRA download (fastq-dump --split-files)
│   │   ├── 16S.R                     # DADA2 pipeline, run per study
│   │   ├── merge.R                   # merges per-study sequence tables; SILVA taxonomy
│   │   ├── 16S_Analysis.Rmd          # merges per-study phyloseq objects -> merged_ps_16s
│   │   └── launcher.sh               # SLURM launcher for the R scripts
│   ├── Metadata/                     # per-study sample sheets (Run, Condition, Study, Tissue Type, Library)
│   │   └── Mapping_16s_files.txt     # combined 16S sample sheet
│   ├── ps_<BioProject>.RData         # one phyloseq object per study (13)
│   └── merged_ps_16s.RData           # merged 16S phyloseq object
│
├── WGS Datasets/                     # shotgun metagenomics
│   ├── Codes/                        # download, trimming, host removal, Kraken2/Bracken, merging
│   ├── Data/<Rank>/                  # merged Bracken tables per BioProject (Domain to Species)
│   └── Filtered_WGS_Data/            # filtered relative abundance, taxonomy and metadata (CSV)
│
├── Bulk-RNAseq Datasets/             # microbial reads from bulk RNA-seq
│   ├── Codes/                        # download, trimming, host removal, Kraken2/Bracken, merging
│   ├── Data/
│   └── Filtered_RNA_Data/            # filtered relative abundance, taxonomy and metadata (CSV / TXT)
│
├── Phyloseq_Objects/                 # analysis-ready R objects
│   ├── ps_16S.RData, ps_wgs.RData, ps_rna.RData, ps_wgs_rna.RData
│   ├── 16S_count.RData, wgs_count.RData, rna_count.RData                       # filtered counts
│   ├── 16S_complete_RelAbun.RData, wgs_complete_RelAbun.RData, rna_complete_RelAbun.RData
│   ├── ps_all.RData                  # merged genus-level object, all three platforms
│   ├── ps_tumor.rds                  # tumor samples only
│   └── Mapping_16s_files.txt, Mapping_wgs_rna.txt                              # sample sheets
│
├── Microbiome_Visualization_Codes/
│   ├── Microbiome_WGS_RNASeq_phyloseq.Rmd            # builds objects; composition, Venn/UpSet, ANCOM-BC2 figures
│   ├── Microbiome_16S_rna_wgs_06272026.Rmd           # diversity, PERMANOVA, ANCOM-BC2, shared signatures
│   └── CRC_CoreScore_platform_transfer_analysis.Rmd  # CoreScore classifier and platform transfer
│
├── CRC_Microbiome_Prediction/
│   ├── codes/
│   │   ├── Microbiome_Prediction.R                   # 16S: screening + LASSO + repeated CV
│   │   └── Microbiome_Prediction_corrected.sas       # WGS and RNA-seq logistic models + repeated CV
│   └── Data/                         # model inputs (metadata, relative abundance, taxonomy)
│
└── Figures/
```

All sample sheets use the same five columns: `Run`, `Condition` (`Tumor` / `Normal`), `Study` (BioProject), `Tissue Type` (`FF` fresh-frozen, `FFPE`, `Mucosa`, `Stool`, `Saliva`) and `Library` (`AMPLICON`, `WGS`, `RNA-Seq`).

---

## Datasets

Sample counts below are taken from the analysis-ready metadata in `CRC_Microbiome_Prediction/Data/`, after filtering and after removing the PCR control (`CNT-PCR`).

### 16S rRNA amplicon: 13 BioProjects, 2,409 samples (1,108 normal, 1,301 tumor)

| BioProject | Tissue type | Normal | Tumor |
|---|---|---:|---:|
| PRJEB46353 | FF / FFPE | 0 | 10 / 10 |
| PRJEB57580 | FF | 101 | 101 |
| PRJEB6070 | Stool | 98 | 127 |
| PRJNA1028103 | Mucosa | 19 | 19 |
| PRJNA1228183 | Stool | 20 | 20 |
| PRJNA298957 | Mucosa | 20 | 78 |
| PRJNA325650 | Mucosa | 24 | 26 |
| PRJNA507548 | Mucosa | 97 | 74 |
| PRJNA534511 | Stool | 318 | 234 |
| PRJNA743150 | FF | 51 | 51 |
| PRJNA899104 | FF / Saliva / Stool | 0 | 53 / 52 / 43 |
| PRJNA941834 | FF | 246 | 288 |
| PRJNA995580 | FF | 114 | 115 |

### Shotgun metagenomics (WGS): 4 BioProjects, 923 samples (297 normal, 626 tumor)

| BioProject | Tissue type | Normal | Tumor |
|---|---|---:|---:|
| PRJEB34333 | FFPE | 40 | 36 |
| PRJEB6070 | Stool | 238 | 406 |
| PRJNA1028158 | Mucosa | 19 | 17 |
| PRJNA941834 | FF | 0 | 167 |

### Bulk RNA-seq: 10 BioProjects, 468 samples (192 normal, 276 tumor)

| BioProject | Tissue type | Normal | Tumor |
|---|---|---:|---:|
| PRJNA1027866 | FF | 0 | 18 |
| PRJNA218851 | FF | 17 | 21 |
| PRJNA565188 | FF | 9 | 9 |
| PRJNA608970 | FF | 32 | 33 |
| PRJNA612305 | FFPE | 24 | 22 |
| PRJNA639943 | FF | 10 | 50 |
| PRJNA743150 | FF | 48 | 49 |
| PRJNA911471 | FF | 18 | 18 |
| PRJNA913584 | FF | 11 | 19 |
| PRJNA996157 | FF | 23 | 37 |

Raw reads are not stored here. Download them from NCBI SRA / ENA using the BioProject accessions above.

---

## Step 1: 16S rRNA amplicon processing

**Folder:** `All_16S_Datasets/Codes/`

1. **Download.** `download.sh` fetches runs with SRA Toolkit (`fastq-dump --split-files`). The script holds one accession list. Replace `IDS` with the run list of each BioProject.
2. **Per-study ASV inference (DADA2)**, using `16S.R`. Each study is processed separately so that error models are learned within a sequencing run:
   - inspect read quality with `plotQualityProfile()`;
   - `filterAndTrim()` with `maxN = 0`, `maxEE = c(2, 2)`, `truncQ = 2` and `rm.phix = TRUE`. `truncLen` is set per study from the quality profiles (the template shows `c(300, 270)` for PRJEB46353). PRJNA534511 was processed as single-end;
   - dereplication, error learning with `learnErrors()`, denoising with `dada()`, then `mergePairs()`;
   - sequence table construction and chimera removal with `removeBimeraDenovo(method = "consensus")`;
   - read tracking at each step, written to `Processing_Reads_new.csv`;
   - ASV FASTA, count table and taxonomy export. ASVs are renamed `ASV_1`, `ASV_2`, …;
   - optional phylogenetic tree: alignment against SILVA in mothur, then `dist.seqs` and `clearcut`.
3. **Merge across studies.**
   - `merge.R` combines the 13 per-study sequence tables with `mergeSequenceTables()`, removes chimeras again and assigns taxonomy with `assignTaxonomy()` against **SILVA nr99 v138.1** (with species).
   - `16S_Analysis.Rmd` loads the 13 per-study phyloseq objects (`ps_<BioProject>.RData`), prefixes sample names with the study ID to avoid collisions, drops the per-study trees and merges them into `merged_ps_16s.RData`.
4. `launcher.sh` submits the R scripts as a SLURM job.

---

## Step 2: Shotgun metagenomic (WGS) processing

**Folder:** `WGS Datasets/Codes/`. All scripts are SLURM batch scripts that run in conda environments.

| Order | Script | Purpose |
|---|---|---|
| 1 | `download.sh` | Download runs with `fastq-dump --split-files` (SRA Toolkit) |
| 2 | `bash.sh` | `gzip` the FASTQ files |
| 3 | `sampleID.sh` | Write the list of paired-end sample IDs (`pair_end_sample_id`) |
| 4 | `trim_galore.sh` | Adapter and quality trimming with `trim_galore --paired --gzip` |
| 5 | `BTMAP.sh` | Host-read removal: Bowtie2 alignment to **GRCh38**. Read pairs that do not align concordantly are kept (`--un-conc`) |
| 5b | `SAMtool.sh` | Alternative host filter from sorted BAMs: keep pairs with both mates unmapped (`samtools view -f 12 -F 256`), then convert back to paired FASTQ |
| 6 | `KRAKEN.sh` | Build the Kraken2 **standard** database (`kraken2-build --standard`) |
| 7 | `KRAKEN_Analysis.sh` | Taxonomic classification of host-depleted pairs: `kraken2 --paired --confidence 0.1 --use-names` |
| 8 | `BRACKEN.sh` | Abundance re-estimation with Bracken (`-r 150`). Run once per rank: `-l D`, `P`, `C`, `O`, `F`, `G`, `S` |
| 9 | `merged.sh` | Merge per-sample Bracken outputs into one taxon × sample table per rank |
| — | `CoASSBM.sh` | Optional co-assembly with MEGAHIT (`--min-contig-len 1000`, k 27–127). Its output is not used by the downstream analysis in this repository |

The merged tables are in `WGS Datasets/Data/<Rank>/<BioProject>_merged_<rank>_clean.tsv`.

---

## Step 3: Bulk RNA-seq microbial read processing

**Folder:** `Bulk-RNAseq Datasets/Codes/`

Microbial reads in host RNA-seq libraries are profiled with the same steps as WGS:

1. `download.sh`: download runs from SRA.
2. `bash.sh`: compress the FASTQ files.
3. `trim_galore.sh`: paired-end trimming.
4. `BTMAP.sh`: Bowtie2 host-read removal against GRCh38 (see [Known issues](#known-issues-and-notes)).
5. `KRAKEN_Analysis.sh`: Kraken2 classification (`--confidence 0.1`, same standard database).
6. `BRACKEN.sh`: Bracken (`-r 150`), shown at species level (`-l S`) and repeated for the other ranks.
7. `merge.sh`: `combine_bracken_outputs.py` merges per-sample outputs into one table per rank (Domain to Species).

---

## Step 4: Phyloseq objects, filtering and harmonisation

**Script:** `Microbiome_Visualization_Codes/Microbiome_WGS_RNASeq_phyloseq.Rmd` (first sections)
**Outputs:** `Phyloseq_Objects/`

1. **Build one phyloseq object per platform** from the merged count table, taxonomy table and sample sheet: `ps_wgs`, `ps_rna` and `ps_16S`. The PCR control sample is removed from `ps_16S`.
2. **Abundance filter.** Counts are converted to relative abundance. Taxa are kept only if they reach **≥ 0.15 % relative abundance in at least 2 samples** (`genefilter::kOverA(2, 0.0015)`). Two versions are saved per platform:
   - `*_count.RData`: filtered **raw counts**, used for alpha diversity and differential abundance;
   - `*_complete_RelAbun.RData`: filtered **relative abundances**, used for composition and prediction.
3. **Genus-level harmonisation.** Each platform is agglomerated to genus (`tax_glom`), and the three platforms are merged into **`ps_all`**.
4. **Export for modelling.** Relative-abundance, taxonomy and metadata tables are written to CSV. These are the files in `Filtered_WGS_Data/`, `Filtered_RNA_Data/` and `CRC_Microbiome_Prediction/Data/`.

---

## Step 5: Cross-platform community analysis

**Script:** `Microbiome_Visualization_Codes/Microbiome_16S_rna_wgs_06272026.Rmd`
**Input:** `ps_all.RData`
**Output folder:** `CRC_cross_platform_results/`

| Section | Method | Output |
|---|---|---|
| Metadata check | Trim labels; set `Normal` as the reference level | `Table_1_sample_counts_by_library_condition_study_tissue.csv` |
| Prevalence filter | Genus level; keep genera present in **≥ 5 %** of samples in **at least one** platform | — |
| Alpha diversity | Observed, Shannon and Simpson (`estimate_richness`), each modelled with `lm(metric ~ Condition * Library + Study + Tissue.Type)` | `Table_2`, `Table_3A–C`, `Fig_1_Shannon_diversity_by_condition_and_library.png` |
| Beta diversity | Bray–Curtis on relative abundance; PCoA | `Fig_2_BrayCurtis_PCoA_condition_library.png` |
| PERMANOVA | `adonis2(bray ~ Condition * Library + Study + Tissue.Type, by = "terms")` | `Table_4` |
| Dispersion | `betadisper` by Condition | `Table_5` |
| Per-platform PERMANOVA | Separate PERMANOVA within each platform | `Table_6` |
| Differential abundance | **ANCOM-BC2**, run separately within each platform (see below) | `Table_7` |
| Shared signatures | Genera significant (q < 0.05) in the **same direction in ≥ 2 platforms** vs. in one platform only | `Table_8`, `Table_9` |
| Effect-size concordance | logFC of each genus across platforms | `Table_10`; volcano, dot-plot and heatmap figures |

**ANCOM-BC2 settings.** Run on raw counts within each platform. Only `Tumor` and `Normal` samples are used. Studies that contain only one condition are dropped, because they carry no information on tumor vs. normal. The model is `fix_formula = Condition + Study`, or `Condition` when only one study remains. `Tissue.Type` is left out because it is confounded with Study. Other settings: `prv_cut = 0.05`, `struc_zero = TRUE`, `neg_lb = TRUE`, BH adjustment, `alpha = 0.05`.

---

## Step 6: Composition, shared genera and ANCOM-BC2 figures

**Script:** `Microbiome_Visualization_Codes/Microbiome_WGS_RNASeq_phyloseq.Rmd` (later sections)

- **Phylum- and family-level composition.** Panel A shows mean composition by platform and condition. Panel B shows sample-level distributions of the most abundant taxa, tested with Wilcoxon rank-sum tests (BH-adjusted) and Wilcoxon effect sizes. Family ranking weights each platform × condition group equally, so the large amplicon cohort does not dominate the selection. Figures are exported as PDF, TIFF and PNG, and the statistics are exported to supplementary Excel workbooks.
- **Shared genera across platforms.** Venn diagrams (`ggVennDiagram`) and UpSet plots (`MicrobiotaProcess::get_upset`, `UpSetR`) of genera detected in each platform, drawn separately for tumor samples (`ps_tumor`) and normal samples. Each comes with exact intersection membership, Kruskal–Wallis tests across platforms, pairwise Wilcoxon tests and a tumor-vs-normal shared-genus comparison.
- **Sequencing depth and alluvial plots** summarise reads per platform and how taxa flow across platforms.
- **ANCOM-BC2 figures.** Tumor vs. normal within each platform (`prv_cut = 0.10`), with structural-zero results, a sensitivity-analysis flag, volcano and forest plots, and a list of genera that are significant in more than one platform (`ANCOMBC2_shared_significant_genera.csv`).

---

## Step 7: CoreScore and platform-transfer analysis

**Script:** `Microbiome_Visualization_Codes/CRC_CoreScore_platform_transfer_analysis.Rmd` (`set.seed(1234)`)

This notebook rebuilds `ps_filt`, the ANCOM-BC2 results and the shared signatures from `ps_all.RData` with the logic of Step 5, so it can be knitted on its own.

1. **Convergent core genus panel.** The genera in the shared-signature table (significant in ≥ 2 platforms) are taken as the panel (`Table_11_core_genus_panel.csv`).
2. **Feature transform.** Centered log-ratio (CLR) of core-genus relative abundances. One global pseudocount (half the smallest non-zero relative abundance across all platforms) keeps values on the same scale across platforms.
3. **CoreScore model.** Cross-fitted elastic-net logistic regression (`glmnet`, `alpha = 0.5`, inner `cv.glmnet` tuned on AUC). Folds are stratified by outcome, with `k = max(2, min(5, floor(minority n / 2)))`. The minority class is bootstrap-oversampled **within training folds only**. Platforms with fewer than 4 samples in the minority class are skipped.
4. **Per-platform evaluation.**
   - A likelihood-ratio test asks whether the out-of-fold CoreScore improves on a Study-only model (`Table_12`).
   - Performance under 10 repetitions of cross-validation: AUC with a bootstrap CI (`pROC`), plus sensitivity and specificity at the Youden cutoff (`Table_13`, `Fig_7`).
5. **Cross-platform transfer.** The model is trained on the largest platform, frozen and applied to the other platforms without retraining. Transferred AUC is compared with the native AUC on the target platform and with a null distribution from **500 label permutations** (`Table_14`, `Fig_8`). Retained performance is reported as `100 × (AUC_transfer − 0.5) / (AUC_native − 0.5)`.
6. **Tissue-stratified repeat.** Repeated-CV performance is computed within each platform × tissue type stratum that has at least 10 samples (`Table_15`).

---

## Step 8: Tumor-status prediction models

**Folder:** `CRC_Microbiome_Prediction/`. Inputs are in `Data/` and scripts are in `codes/`.

| Platform | Script | Feature set | Selection | Model | Validation |
|---|---|---|---|---|---|
| 16S | `Microbiome_Prediction.R` | Top 5 % of ASVs by mean relative abundance (804 ASVs) | Univariable logistic screening, P < 0.20; then 10-fold CV LASSO (`glmnet`, `alpha = 1`; λ.min and λ.1se) | LASSO logistic | Stratified **4-fold CV × 10 repeats** (`caret::createFolds`). Inner 10-fold LASSO at λ.1se in each training fold; zero-variance filter on training data only. Per-repeat AUC and Youden cutoff. Feature stability is the % of the 40 models that select each ASV, and **≥ 80 %** counts as stable |
| WGS | `Microbiome_Prediction_corrected.sas` | Top 20 taxa (top 5 %) by mean relative abundance, scaled to percentage points | Univariable logistic regression, P < 0.05 | Multivariable logistic (`PROC LOGISTIC`) | Stratified 4-fold CV × 10 repeats (`PROC SURVEYSELECT`, fixed seeds). Per-repeat AUC; accuracy, sensitivity, specificity, PPV and NPV at the Youden cutoff; plus apparent AUC |
| WGS sensitivity | same | Same procedure with **fresh-frozen (FF) samples excluded** (N = 756) | as above | as above | as above |
| RNA-seq | same | Top 5 % of species-annotated taxa (38 taxa) | Stepwise logistic (`SLENTRY = SLSTAY = 0.20`) | Multivariable logistic | as above |

**Running the models**

- **R (16S):** from the repository root, run `Rscript CRC_Microbiome_Prediction/codes/Microbiome_Prediction.R`. The script reads `MICROBIOME_DATA_DIR`, which defaults to `data`, so set it to the input folder:
  ```bash
  MICROBIOME_DATA_DIR=CRC_Microbiome_Prediction/Data Rscript CRC_Microbiome_Prediction/codes/Microbiome_Prediction.R
  ```
  Required packages: `data.table`, `readxl`, `dplyr`, `pROC`, `caret` and `glmnet`.
  The 16S relative-abundance table (`otu_relative_abundance_from_amp_complete_ps.csv`) is **not in the repository** because it is larger than GitHub's 25 MB upload limit. Regenerate it from `Phyloseq_Objects/16S_complete_RelAbun.RData`, or download it from *[link to be added]*.
- **SAS 9.4 / SAS Studio (WGS, RNA-seq):** at the top of the script, set `%let path = ...;` to the folder that holds the six WGS and RNA-seq CSV files. Then submit the script in a fresh session. Results go to the SAS output window.

---

## Software requirements

Tool versions are not pinned in the scripts. Record the versions you used (for example with `conda env export` and `sessionInfo()`) when you reproduce the analysis.

**Command line / HPC** (SLURM; each tool in its own conda environment)
- SRA Toolkit (`fastq-dump`)
- Trim Galore
- Bowtie2 with a GRCh38 index
- SAMtools
- Kraken2 with the standard database
- Bracken, including `combine_bracken_outputs.py`
- MEGAHIT (optional)
- mothur (optional, only for the per-study 16S trees)

**R / Bioconductor**
- Amplicon processing: `dada2`, `phyloseq`, `DECIPHER`, `ShortRead`, `phangorn`, `ape`, `biomformat`
- Filtering and diversity: `genefilter`, `vegan`, `microbiome`, `microbiomeutilities`, `metagMisc`
- Differential abundance: `ANCOMBC` (ANCOM-BC2)
- Modelling: `glmnet`, `pROC`, `caret`, `broom`
- Visualisation: `tidyverse`, `ggplot2`, `ggpubr`, `rstatix`, `pheatmap`, `patchwork`, `ggrepel`, `ggalluvial`, `ggVennDiagram`, `VennDiagram`, `UpSetR`, `MicrobiotaProcess`, `RColorBrewer`, `scales`
- Export: `openxlsx`, `data.table`, `readxl`

The 16S launcher on the HPC loads the module `R-bundle-CRAN/2025.10-foss-2025a`.

**SAS:** SAS 9.4 or SAS Studio, for `Microbiome_Prediction_corrected.sas`.

---

## Reproducing the analysis

Steps 1–3 need an HPC cluster and the raw data. Steps 4–8 can be run on a workstation from the objects in this repository.

```bash
git clone https://github.com/Adamyazori/Cross-Platform-Microbiome-Profiling-in-Colorectal-Cancer-Evaluating-the-Reliability-and-Limitations-.git
cd Cross-Platform-Microbiome-Profiling-in-Colorectal-Cancer-Evaluating-the-Reliability-and-Limitations-
```

1. **Raw data (optional).** Edit the accession list and paths in each `download.sh`, then submit the scripts in the order given in Steps 1–3 (`sbatch <script>.sh`). All scripts contain absolute paths from the original cluster (`/mnt/scratch/...`). Change these paths, and the `--mail-user` line, before running.
2. **Start from processed objects.** Copy `Phyloseq_Objects/ps_all.RData` into `Microbiome_Visualization_Codes/` (the notebooks call `load("ps_all.RData")` relative to their own folder).
3. Knit `Microbiome_16S_rna_wgs_06272026.Rmd` to produce the diversity, PERMANOVA and ANCOM-BC2 tables.
4. Knit `CRC_CoreScore_platform_transfer_analysis.Rmd` to produce the CoreScore and platform-transfer results.
5. Run the prediction scripts as described in [Step 8](#step-8--tumor-status-prediction-models).

`Microbiome_WGS_RNASeq_phyloseq.Rmd` (about 17,000 lines) holds the object construction and the publication figures. It reads its inputs from local Windows paths (`F:/...`), so update `setwd()` and the file paths before running it.

---

## Known issues and notes

- **Leakage in the prediction scripts.** In `CRC_Microbiome_Prediction/`, the top-5 % ranking and the univariable or stepwise screening are done on the full dataset **before** the outer cross-validation. Cross-validated AUCs may therefore be optimistic. The CoreScore notebook does its model fitting and class balancing within training folds, but its core genus panel also comes from ANCOM-BC2 on the full data. No study-level (leave-one-study-out) validation is included.
- **Execution status.** The SAS & R scripts was rerun in SAS & R Studio for reproducibility of the RNA-seq & WGS cross-validation has been run and confirmed in an R studio on windows. The R prediction script has been execution-tested end to end in this system and therefore its application in other systems has not been validated.
- **Host-removal script for RNA-seq.** `Bulk-RNAseq Datasets/Codes/BTMAP.sh, SAMtools.sh, trimGalore.sh and/or Bowtie2.sh` is/are a copy of the WGS script (same scripts were used with just minor changes), and its input path still points to a WGS folder (`eg PRJNA941834/WGS/TRIM`). Hence all RNA-seq/WGS raw sample processing were adopted for one another..
- **Extra WGS tables.** `WGS Datasets/Data/` contains merged tables for PRJNA995580, which is not among the four BioProjects in the analysis-ready WGS metadata.
- **Metadata whitespace.** Two RNA-seq samples (SRR22801652, SRR22801653) have a trailing space in the study label (`"PRJNA913584 "`). The analysis notebooks apply `trimws()`, but a raw `table()` will list PRJNA913584 twice.
- **PERMANOVA permutations.** `adonis2` uses `permutations = 99` in the base notebook. Increase this (for example to 999) for final P values.
- **Folder names with spaces** (`WGS Datasets/`, `Bulk-RNAseq Datasets/`) must be quoted on the command line.
- **Data redistribution.** The processed tables come from public datasets. Check each source's terms before redistributing.

---

## Citation and contact

If you use this code or the processed data, please cite:

> Adams S, *et al.* Platform-aware microbial signatures classify colorectal tumors: a cross-platform comparison. *[Journal, year, DOI to be added]*

Please also cite the original studies behind each BioProject listed in [Datasets](#datasets), and the tools listed above (DADA2, Kraken2, Bracken, phyloseq, ANCOM-BC2, glmnet and others).

**Contact:** Seidu Adams, Michigan State University (adamssei@msu.edu)

**License:** *[none specified; add a LICENSE file, for example MIT for code and CC BY 4.0 for data]*
