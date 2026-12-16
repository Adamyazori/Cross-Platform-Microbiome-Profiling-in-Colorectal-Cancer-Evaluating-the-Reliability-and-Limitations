# Usage: Rscript 02_run_models.R <WGS|WGS_noFF|RNAseq|S16>
# Repeated stratified 4-fold CV (10 repetitions) and leave-one-study-out validation,
# both with the uniformly nested pipeline in 00_functions.R.
args <- commandArgs(trailingOnly = TRUE); plat <- if (length(args)) args[1] else PLATFORM
source("reviewer2_validation/code/00_functions.R")
dat <- readRDS("reviewer2_validation/intermediate/relabun_all_platforms.rds")
src <- if (plat == "WGS_noFF") "WGS" else plat
X <- dat[[src]]$X; m <- dat[[src]]$meta
if (plat == "WGS_noFF") { keep <- m$Tissue.Type != "FF"; X <- X[keep, ]; m <- m[keep, ] }
P_FULL <- ncol(X); EXCL_MAX_SUM <- NA
if (ncol(X) > 3000) {                       # memory saving for 16S only; exactness checked in fit_nested()
  cs <- colSums(X); o <- order(cs, decreasing = TRUE)
  EXCL_MAX_SUM <- max(cs[o[-(1:3000)]]); X <- X[, o[1:3000]]; invisible(gc())
}
y <- as.integer(m$Condition == "Tumor")
out <- file.path("reviewer2_validation/results", plat); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
cv <- repeated_cv(X, y)
write.csv(cv$per_rep, file.path(out, "repeatedCV_per_repetition.csv"), row.names = FALSE)
write.csv(summ_cv(cv$per_rep), file.path(out, "repeatedCV_summary.csv"), row.names = FALSE)
write.csv(cv$selection, file.path(out, "repeatedCV_selected_features_per_fold.csv"), row.names = FALSE)
write.csv(cv$oof, file.path(out, "repeatedCV_out_of_fold_predictions.csv"), row.names = FALSE)
fr <- table(unlist(strsplit(cv$selection$selected, ";"))) / nrow(cv$selection)
tx <- dat[[src]]$tax
stab <- data.frame(feature = names(fr), selection_frequency = as.numeric(fr))
stab <- cbind(stab, tx[stab$feature, intersect(c("Genus","Species"), colnames(tx)), drop = FALSE])
write.csv(stab[order(-stab$selection_frequency), ], file.path(out, "repeatedCV_feature_stability.csv"), row.names = FALSE)
lo <- loso(X, y, m$Study)
write.csv(lo$per_study, file.path(out, "LOSO_per_study.csv"), row.names = FALSE)
write.csv(lo$preds, file.path(out, "LOSO_predictions.csv"), row.names = FALSE)
write.csv(lo$selection, file.path(out, "LOSO_selected_features.csv"), row.names = FALSE)
both <- lo$per_study[lo$per_study$n_tumor > 0 & lo$per_study$n_normal > 0, ]
pooled <- metrics(lo$preds$y, lo$preds$prob, 0.5)$AUC
lsum <- data.frame(platform = plat, n_studies = nrow(lo$per_study), n_studies_with_both_classes = nrow(both),
                   median_study_AUC = median(both$AUC), min_study_AUC = min(both$AUC), max_study_AUC = max(both$AUC),
                   sample_weighted_mean_study_AUC = weighted.mean(both$AUC, both$n_test),
                   pooled_AUC_all_heldout_predictions = pooled)
write.csv(lsum, file.path(out, "LOSO_summary.csv"), row.names = FALSE)
cat(plat, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
print(summ_cv(cv$per_rep)); print(lo$per_study[, c("held_out_study","n_tumor","n_normal","AUC","AUC_lower95","AUC_upper95","Sensitivity","Specificity","n_selected")], digits = 3); print(lsum, digits = 3)
