# Within-BioProject cross-platform comparisons (cohort held constant)
#   PRJEB6070   : WGS (stool) vs 16S (stool)          tumor vs normal
#   PRJNA743150 : RNA-seq (FF) vs 16S (FF)            tumor vs normal
#   PRJNA941834 : WGS (FF tumors only) vs 16S tumors  tumor composition only (no WGS normals)
# Genus names: WGS/RNA-seq use NCBI names (Kraken2); 16S uses SILVA-style names, some of which
# merge genera ("Escherichia-Shigella"). An NCBI genus is mapped to a 16S name when the names are
# identical or the NCBI genus is one component of a hyphen-joined 16S name.
source("reviewer2_validation/code/00_functions.R")
dat <- readRDS("reviewer2_validation/intermediate/relabun_all_platforms.rds")
out <- "reviewer2_validation/results/paired_bioprojects"; dir.create(out, recursive = TRUE, showWarnings = FALSE)

genus_table <- function(p) {               # samples x genus, percent relative abundance, unassigned genus dropped
  g <- as.character(dat[[p]]$tax[colnames(dat[[p]]$X), "Genus"]); ok <- !is.na(g) & g != ""
  G <- t(rowsum(t(dat[[p]]$X[, ok]), g[ok])); G }
G <- lapply(c(WGS = "WGS", RNAseq = "RNAseq", S16 = "S16"), genus_table)
s16_names <- colnames(G$S16)
comp <- lapply(strsplit(s16_names, "-"), function(z) z[grepl("^[A-Z][a-z]+$", z)])
to16 <- function(gn) sapply(gn, function(x) { if (x %in% s16_names) return(x)
  h <- s16_names[sapply(comp, function(z) x %in% z)]; if (length(h)) h[1] else x })
harm <- function(M) { nn <- to16(colnames(M)); t(rowsum(t(M), nn)) }
G$WGS <- harm(G$WGS); G$RNAseq <- harm(G$RNAseq)
saveRDS(G, "reviewer2_validation/intermediate/genus_tables_harmonized.rds")

meta <- lapply(dat, `[[`, "meta")
sub <- function(p, proj, cond = NULL) { m <- meta[[p]]; i <- m$Study == proj; if (!is.null(cond)) i <- i & m$Condition == cond; rownames(m)[i] }

fc_table <- function(p, proj) {            # per-genus tumor vs normal effect within one project/platform
  ids <- sub(p, proj); y <- meta[[p]][ids, "Condition"]; M <- G[[p]][ids, , drop = FALSE]
  prev <- colMeans(M > 0); M <- M[, prev >= 0.10, drop = FALSE]
  data.frame(genus = colnames(M), prevalence = prev[colnames(M)],
             mean_T = colMeans(M[y == "Tumor", , drop = FALSE]), mean_N = colMeans(M[y == "Normal", , drop = FALSE]),
             log2FC = log2((colMeans(M[y == "Tumor", , drop = FALSE]) + 1e-4) / (colMeans(M[y == "Normal", , drop = FALSE]) + 1e-4)),
             p = apply(M, 2, function(v) suppressWarnings(wilcox.test(v[y == "Tumor"], v[y == "Normal"], exact = FALSE)$p.value)),
             row.names = NULL) |> transform(q = p.adjust(p, "BH"))
}

concord <- function(a, b, label) {
  m <- merge(a, b, by = "genus", suffixes = c("_A", "_B"))
  sigA <- m$q_A < 0.05; sigB <- m$q_B < 0.05; both <- sigA & sigB
  ct <- if (nrow(m) >= 5) cor.test(m$log2FC_A, m$log2FC_B, method = "spearman", exact = FALSE) else list(estimate = NA, p.value = NA)
  list(table = m, summary = data.frame(comparison = label, genera_A = nrow(a), genera_B = nrow(b), shared_genera = nrow(m),
       spearman_rho_log2FC = unname(ct$estimate), spearman_p = ct$p.value,
       sig_A = sum(sigA), sig_B = sum(sigB), sig_both = sum(both),
       sig_both_same_direction = sum(both & sign(m$log2FC_A) == sign(m$log2FC_B))))
}

pairs <- list(c("PRJEB6070", "WGS", "S16"), c("PRJNA743150", "RNAseq", "S16"))
summ <- list(); base <- list(); cvres <- list()
for (pr in pairs) {
  proj <- pr[1]; A <- pr[2]; B <- pr[3]
  # 1. within-project nested repeated CV on each platform (same pipeline as the main models)
  for (p in c(A, B)) {
    ids <- sub(p, proj); X <- dat[[p]]$X[ids, ]; X <- X[, colSums(X) > 0]; y <- as.integer(meta[[p]][ids, "Condition"] == "Tumor")
    P_FULL <- ncol(X); EXCL_MAX_SUM <- NA
    cv <- repeated_cv(X, y); s <- summ_cv(cv$per_rep)
    cvres[[paste(proj, p)]] <- data.frame(project = proj, platform = p, n = length(y), n_tumor = sum(y), n_normal = sum(1 - y),
                                         AUC_mean = s$mean[s$Metric == "AUC"], AUC_sd = s$sd[s$Metric == "AUC"])
    write.csv(cv$per_rep, file.path(out, paste0(proj, "_", p, "_withinproject_repeatedCV_per_repetition.csv")), row.names = FALSE)
  }
  # 2. genus-level tumor vs normal concordance, same project
  fa <- fc_table(A, proj); fb <- fc_table(B, proj)
  cc <- concord(fa, fb, paste(proj, A, "vs", B, "(same project)"))
  write.csv(cc$table, file.path(out, paste0(proj, "_", A, "_vs_", B, "_genus_log2FC.csv")), row.names = FALSE)
  summ[[proj]] <- cc$summary
  # 3. baseline: same platform-A project against platform-B projects from OTHER cohorts
  for (q in setdiff(unique(meta[[B]]$Study), proj)) {
    yq <- meta[[B]][sub(B, q), "Condition"]; if (length(unique(yq)) < 2) next
    base[[paste(proj, q)]] <- concord(fa, fc_table(B, q), paste(proj, A, "vs", q, B, "(different project)"))$summary
  }
}
write.csv(do.call(rbind, cvres), file.path(out, "withinproject_nestedCV_AUC.csv"), row.names = FALSE)
write.csv(do.call(rbind, summ), file.path(out, "same_project_log2FC_concordance.csv"), row.names = FALSE)
write.csv(do.call(rbind, base), file.path(out, "baseline_different_project_log2FC_concordance.csv"), row.names = FALSE)

# 4. PRJNA941834: tumor composition, WGS FF tumors vs 16S tumors of the same project, with other-cohort baseline
compo <- function(idsA, MA, idsB, MB, label) {
  a <- MA[idsA, , drop = FALSE]; b <- MB[idsB, , drop = FALSE]
  pa <- colMeans(a > 0); pb <- colMeans(b > 0); ga <- names(pa)[pa >= 0.10]; gb <- names(pb)[pb >= 0.10]
  sh <- intersect(ga, gb); u <- union(ga, gb)
  ra <- colMeans(a)[sh]; rb <- colMeans(b)[sh]
  ct <- if (length(sh) >= 5) cor.test(ra, rb, method = "spearman", exact = FALSE) else list(estimate = NA, p.value = NA)
  data.frame(comparison = label, n_A = nrow(a), n_B = nrow(b), genera_A = length(ga), genera_B = length(gb),
             shared = length(sh), jaccard = length(sh) / length(u), spearman_rho_mean_abundance = unname(ct$estimate), spearman_p = ct$p.value)
}
wT <- sub("WGS", "PRJNA941834", "Tumor")
cres <- list(compo(wT, G$WGS, sub("S16", "PRJNA941834", "Tumor"), G$S16, "WGS PRJNA941834 FF tumors vs 16S PRJNA941834 tumors (same project)"))
for (q in setdiff(unique(meta$S16$Study), "PRJNA941834")) { ids <- sub("S16", q, "Tumor"); if (length(ids) < 10) next
  cres[[q]] <- compo(wT, G$WGS, ids, G$S16, paste("WGS PRJNA941834 FF tumors vs 16S", q, "tumors (different project)")) }
cres <- do.call(rbind, cres); write.csv(cres, file.path(out, "PRJNA941834_tumor_composition_concordance.csv"), row.names = FALSE)
a <- G$WGS[wT, ]; b <- G$S16[sub("S16", "PRJNA941834", "Tumor"), ]
gl <- union(colnames(a), colnames(b))
detail <- data.frame(genus = gl, WGS_prevalence = colMeans(a > 0)[gl], WGS_mean_pct = colMeans(a)[gl],
                     S16_prevalence = colMeans(b > 0)[gl], S16_mean_pct = colMeans(b)[gl])
detail[is.na(detail)] <- 0
write.csv(detail[order(-(detail$WGS_mean_pct + detail$S16_mean_pct)), ], file.path(out, "PRJNA941834_tumor_genus_detail.csv"), row.names = FALSE)

print(do.call(rbind, cvres), digits = 3); print(do.call(rbind, summ), digits = 3)
b <- do.call(rbind, base); print(b[, c("comparison","shared_genera","spearman_rho_log2FC","sig_both","sig_both_same_direction")], digits = 3)
print(cres[, c("comparison","shared","jaccard","spearman_rho_mean_abundance")], digits = 3)
