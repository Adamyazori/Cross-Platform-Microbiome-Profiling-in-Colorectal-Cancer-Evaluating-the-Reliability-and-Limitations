# Reviewer 2 validation analyses

Analyses requested by Reviewer 2: (1) leave-one-study-out (LOSO) validation, (2) uniformly nested feature
selection, (3) within-BioProject cross-platform comparisons for the three BioProjects that appear in two platforms.

## Run order (R 4.5; packages phyloseq, glmnet 5.0, pROC 1.19)
1. `code/01_prepare_data.R`  - builds `intermediate/relabun_all_platforms.rds` from the phyloseq relative-abundance
   objects (`wgs_complete_RelAbun.RData`, `rna_complete_RelAbun.RData`, `16S_complete_RelAbun.RData`; folder set by
   env var `PHYLOSEQ_DIR`). Converts to percent relative abundance, trims the trailing space in "PRJNA913584 ",
   and relabels the WGS fresh-frozen tumors from PRJNA995580 to their correct accession PRJNA941834.
2. `code/02_run_models.R <WGS|WGS_noFF|RNAseq|S16>` - repeated nested CV and LOSO for one model.
3. `code/03_paired_bioprojects.R` - within-BioProject comparisons.
Shared functions: `code/00_functions.R`. Run from the folder that contains `reviewer2_validation/`.

## Pipeline (identical for every platform; all outcome-dependent steps inside the training data)
1. Candidate features = top 5% of taxa by mean relative abundance in the training set.
2. Univariable logistic regression per candidate; keep Wald P < 0.20.
3. LASSO logistic regression (glmnet, alpha = 1), lambda.1se from 10-fold inner CV (binomial deviance).
4. Classification cutoff = Youden index on the training-set predictions; applied unchanged to held-out samples.
- Repeated CV: 4 folds stratified by tumor/normal status, 10 repetitions; AUC per repetition from pooled out-of-fold
  predictions; mean and SD over repetitions.
- LOSO: train on all other BioProjects, predict the held-out BioProject; AUC with DeLong 95% CI for held-out projects
  with both tumor and normal samples; sensitivity only for tumor-only projects.
- 16S only: to fit in memory, the 3,000 ASVs with the largest total abundance are retained; the top 5% is still
  computed against all 16,076 ASVs (k = 804), and each fit checks that no dropped ASV could have entered the top 5%
  (the run stops otherwise; it never stopped).

## Differences from the published models (read before comparing numbers)
The published WGS and RNA-seq models used univariable screening/stepwise selection in SAS with screening done once on
all samples; the published 16S model used LASSO in R with screening on all samples. Here one LASSO pipeline is used for
all platforms and every selection step is repeated inside each training set. The change in AUC therefore reflects both
nesting and the change of selection method for WGS and RNA-seq; for 16S the method is the same and the change reflects
nesting.

## Within-BioProject comparisons
- PRJEB6070 (WGS stool vs 16S stool) and PRJNA743150 (RNA-seq FF vs 16S FF): nested repeated CV within the project
  on each platform; genus-level log2 fold change (tumor/normal mean relative abundance, pseudocount 1e-4) and Wilcoxon
  test (BH-adjusted) for genera with >= 10% prevalence in that project; Spearman correlation of log2FC between platforms;
  baseline = same comparison against 16S projects from other cohorts.
- PRJNA941834 (WGS fresh-frozen tumors only vs 16S tumors): no WGS normals, so tumor composition only: shared genera
  (>= 10% prevalence), Jaccard index, Spearman correlation of mean abundance; baseline = other 16S projects' tumors.
- Genus names: NCBI names (WGS/RNA-seq) are mapped to 16S names when identical or when the NCBI genus is one part of a
  hyphen-joined 16S name (e.g. Escherichia -> Escherichia-Shigella). Genera split or renamed in only one taxonomy
  (e.g. Phocaeicola, present in the WGS data but absent from the 16S taxonomy used here) remain unmatched.

## Outputs
- `results/SUMMARY_all_models.csv` - one row per model.
- `results/<model>/` - repeatedCV_summary, per repetition, out-of-fold predictions, selected features per fold,
  feature stability; LOSO per study, predictions, selected features, summary.
- `results/paired_bioprojects/` - within-project CV AUCs, genus log2FC tables, concordance and baselines,
  PRJNA941834 composition concordance and genus detail.
- `intermediate/genus_tables_harmonized.rds` - harmonized genus tables. `relabun_all_platforms.rds` is not included
  in the archive because of its size; `code/01_prepare_data.R` regenerates it.
- `sessionInfo.txt`
