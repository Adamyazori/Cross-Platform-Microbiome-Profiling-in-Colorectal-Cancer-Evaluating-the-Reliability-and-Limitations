# Reviewer 2 validation: shared functions
# Uniformly nested pipeline, applied identically to WGS, RNA-seq and 16S.
# Every step that looks at the outcome is done INSIDE the training data only:
#   1. candidate taxa = top 5% of taxa by mean relative abundance in the training set
#   2. univariable logistic screening, keep taxa with Wald P < 0.20
#   3. LASSO logistic regression (glmnet, alpha = 1), lambda.1se chosen by
#      10-fold inner cross-validation on the training set (binomial deviance)
#   4. classification cutoff = Youden index on the training-set predictions
# The held-out samples are used only to compute performance.
suppressMessages({library(glmnet); library(pROC)})

TOP_FRAC <- 0.05; SCREEN_P <- 0.20; INNER_FOLDS <- 10

screen_p <- function(X, y) {           # Wald P of univariable logistic regression, per column
  apply(X, 2, function(x) {
    if (sd(x) == 0) return(1)
    f <- suppressWarnings(glm.fit(cbind(1, x), y, family = binomial()))
    co <- tryCatch(summary.glm(structure(f, class = c("glm","lm")))$coefficients, error = function(e) NULL)
    if (is.null(co) || nrow(co) < 2) return(1)
    co[2, 4] })
}

predict_nested <- function(fit, Xte, prev) {
  if (is.null(fit$model)) return(rep(prev, nrow(Xte)))
  as.numeric(predict(fit$model, Xte[, fit$keep, drop = FALSE], s = "lambda.1se", type = "response"))
}

fit_nested <- function(Xtr, ytr, seed) {
  # P_FULL: number of taxa before any memory-saving reduction (top-5% is always of the full set).
  # EXCL_MAX_SUM: largest total abundance of a taxon dropped for memory; a dropped taxon can only
  # enter the training top 5% if EXCL_MAX_SUM / n_train exceeds the k-th training mean (checked).
  pfull <- if (exists("P_FULL") && !is.na(P_FULL)) P_FULL else ncol(Xtr)
  k <- ceiling(TOP_FRAC * pfull)
  cm <- colMeans(Xtr); cand <- order(cm, decreasing = TRUE)[seq_len(k)]
  if (exists("EXCL_MAX_SUM") && !is.na(EXCL_MAX_SUM) && sort(cm, decreasing = TRUE)[k] <= EXCL_MAX_SUM / nrow(Xtr))
    stop("A taxon removed for memory could have entered the top 5%; enlarge the retained set")
  p <- screen_p(Xtr[, cand, drop = FALSE], ytr)
  keep <- colnames(Xtr)[cand][p < SCREEN_P]
  out <- list(n_candidates = k, n_screened = length(keep), selected = character(0), coef = NULL, model = NULL, keep = keep)
  if (length(keep) >= 2) {
    set.seed(seed)
    cv <- cv.glmnet(Xtr[, keep, drop = FALSE], ytr, family = "binomial", alpha = 1,
                    nfolds = INNER_FOLDS, type.measure = "deviance")
    b <- as.matrix(coef(cv, s = "lambda.1se")); sel <- rownames(b)[b[, 1] != 0 & rownames(b) != "(Intercept)"]
    out$model <- cv; out$selected <- sel; out$coef <- b
  }
  out$prev <- mean(ytr)
  ptr <- predict_nested(out, Xtr, out$prev)
  out$cutoff <- if (length(unique(ptr)) > 1) {
    r <- roc(ytr, ptr, quiet = TRUE, direction = "<")
    coords(r, "best", best.method = "youden", ret = "threshold", transpose = FALSE)$threshold[1]
  } else 0.5
  out
}

metrics <- function(y, p, cut) {
  pred <- as.integer(p >= cut)
  tp <- sum(pred == 1 & y == 1); tn <- sum(pred == 0 & y == 0); fp <- sum(pred == 1 & y == 0); fn <- sum(pred == 0 & y == 1)
  auc <- if (length(unique(y)) == 2) as.numeric(auc(roc(y, p, quiet = TRUE, direction = "<"))) else NA
  data.frame(AUC = auc, Sensitivity = if (tp + fn) tp / (tp + fn) else NA, Specificity = if (tn + fp) tn / (tn + fp) else NA,
             Accuracy = (tp + tn) / length(y), PPV = if (tp + fp) tp / (tp + fp) else NA, NPV = if (tn + fn) tn / (tn + fn) else NA)
}

strat_folds <- function(y, k, seed) {     # folds stratified by tumor/normal status
  set.seed(seed); f <- integer(length(y))
  for (cl in unique(y)) { i <- which(y == cl); f[i] <- sample(rep_len(seq_len(k), length(i))) }
  f
}

# Repeated stratified k-fold CV, whole pipeline re-run inside every training fold.
# AUC per repetition is computed on that repetition's pooled out-of-fold predictions;
# each held-out sample is classified with the cutoff of the model that predicted it.
repeated_cv <- function(X, y, reps = 10, k = 4, seed0 = 20261213) {
  per_rep <- list(); sel <- list(); oof_all <- list()
  for (r in seq_len(reps)) {
    f <- strat_folds(y, k, seed0 + r); p <- numeric(length(y)); cuts <- numeric(length(y))
    for (j in seq_len(k)) {
      tr <- f != j; te <- f == j
      fit <- fit_nested(X[tr, , drop = FALSE], y[tr], seed = seed0 + 100 * r + j)
      p[te] <- predict_nested(fit, X[te, , drop = FALSE], fit$prev); cuts[te] <- fit$cutoff
      sel[[length(sel) + 1]] <- data.frame(rep = r, fold = j, n_candidates = fit$n_candidates,
                                           n_screened = fit$n_screened, n_selected = length(fit$selected),
                                           selected = paste(fit$selected, collapse = ";"))
    }
    m <- metrics(y, p, 0.5)
    m2 <- metrics(y, as.numeric(p >= cuts), 0.5)
    m[, c("Sensitivity","Specificity","Accuracy","PPV","NPV")] <- m2[, c("Sensitivity","Specificity","Accuracy","PPV","NPV")]
    per_rep[[r]] <- cbind(rep = r, m)
    oof_all[[r]] <- data.frame(rep = r, sample = rownames(X), y = y, prob = p, cutoff = cuts)
  }
  list(per_rep = do.call(rbind, per_rep), selection = do.call(rbind, sel), oof = do.call(rbind, oof_all))
}

# Leave-one-study-out: train the whole pipeline on all other studies, test on the held-out study
loso <- function(X, y, study, seed0 = 20261213) {
  res <- list(); preds <- list(); sel <- list(); studies <- sort(unique(study))
  for (s in studies) {
    tr <- study != s; te <- study == s
    fit <- fit_nested(X[tr, , drop = FALSE], y[tr], seed = seed0 + match(s, studies))
    p <- predict_nested(fit, X[te, , drop = FALSE], fit$prev)
    m <- metrics(y[te], p, fit$cutoff)
    ci <- if (length(unique(y[te])) == 2 && length(unique(p)) > 1)
      as.numeric(ci.auc(roc(y[te], p, quiet = TRUE, direction = "<"), method = "delong")) else c(NA, NA, NA)
    res[[s]] <- data.frame(held_out_study = s, n_test = sum(te), n_tumor = sum(y[te] == 1), n_normal = sum(y[te] == 0),
                           n_train = sum(tr), m, AUC_lower95 = ci[1], AUC_upper95 = ci[3],
                           train_cutoff = fit$cutoff, n_screened = fit$n_screened, n_selected = length(fit$selected))
    preds[[s]] <- data.frame(held_out_study = s, sample = rownames(X)[te], y = y[te], prob = p, cutoff = fit$cutoff)
    sel[[s]] <- data.frame(held_out_study = s, n_selected = length(fit$selected), selected = paste(fit$selected, collapse = ";"))
  }
  list(per_study = do.call(rbind, res), preds = do.call(rbind, preds), selection = do.call(rbind, sel))
}

summ_cv <- function(pr) {
  data.frame(Metric = names(pr)[-1], t(sapply(pr[, -1], function(v) c(mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE),
             min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE)))), check.names = FALSE, row.names = NULL)
}
