# R1-M1, step 2: does an intercept change the marker calls on Xenium human
# breast cancer replicate 1?
#
# Three models, each with and without the background (negative-control) vectors:
#   published       no intercept in the lasso, none in the final glm
#   glm_intercept   lasso as published, intercept in the final glm only
#   both_intercept  intercept in the lasso and in the final glm
# The fit is a copy of the single-sample path of jazzPanda::lasso_markers
# (jazzPanda/R/lasso_markers.R lines 105-134 lasso, 375-429 glm and calls) with
# two switches. All models use the same cross-validation folds per gene.
#
# Run from the repo root, after step 1:
#   Rscript revision/R1-M1/R1-M1_02_intercept_test.R

suppressPackageStartupMessages({
    library(jazzPanda)
    library(glmnet)
    library(caret)
    library(here)
})
out_dir <- here::here("revision", "R1-M1", "results")
v <- readRDS(file.path(out_dir, "R1-M1_rep1_vectors.Rds"))
seed <- 589    # published: mg_xenium_human_breast_cancer.R line 160
n_fold <- 10   # package default, used by the published run

arms <- data.frame(arm = c("published", "glm_intercept", "both_intercept"),
                   lasso_int = c(FALSE, FALSE, TRUE),
                   glm_int = c(FALSE, TRUE, TRUE))

# stratified folds, as lasso_markers.R lines 105-122
make_folds <- function(y) {
    mod_count <- y + runif(length(y), min = 0.001, max = 0.01)
    qt <- cut(mod_count, breaks = quantile(mod_count, probs = seq(0, 1, by = 0.2)),
              include.lowest = TRUE, labels = FALSE)
    folds <- createFolds(qt, k = n_fold, list = TRUE, returnTrain = FALSE)
    fold_id <- rep(NA, length(y))
    for (fd in seq_along(folds)) fold_id[folds[[fd]]] <- fd
    fold_id
}

# lasso on the cluster vectors, then glm on the kept clusters plus background.
# Returns the glm coefficient table, or NULL if the lasso keeps no cluster.
fit_gene <- function(y, cl, bg, fold_id, lasso_int, glm_int) {
    cvfit <- cv.glmnet(x = cl, y = y, family = "gaussian", alpha = 1,
                       standardize = TRUE, intercept = lasso_int, keep = TRUE,
                       foldid = fold_id)
    best <- glmnet(x = cl, y = y, family = "gaussian", alpha = 1,
                   standardize = TRUE, lambda = cvfit$lambda.min,
                   intercept = lasso_int)
    b <- as.matrix(coef(best))[, 1]
    sel <- setdiff(names(b)[b != 0], "(Intercept)")
    if (length(sel) == 0) return(NULL)
    dat <- data.frame(gene = y, cbind(cl[, sel, drop = FALSE], bg))
    f <- if (glm_int) gene ~ . else gene ~ . + 0
    summary(glm(f, data = dat, family = "gaussian"))$coefficients
}

# the package's calling rule: positive terms with p <= 0.05, smallest p first;
# a gene whose first term is a background vector is NoSig. The intercept is
# never a candidate.
call_top <- function(tab, nc_names) {
    out <- list(top_cluster = "NoSig", glm_coef = 0, path = "no_lasso",
                n_sig_real = 0L, bg_sig = FALSE,
                intercept = NA_real_, intercept_p = NA_real_)
    if (is.null(tab)) return(out)
    if ("(Intercept)" %in% rownames(tab)) {
        out$intercept <- tab["(Intercept)", 1]
        out$intercept_p <- tab["(Intercept)", 4]
    }
    tab <- tab[rownames(tab) != "(Intercept)", , drop = FALSE]
    sig <- tab[tab[, 4] <= 0.05 & tab[, 1] > 0, , drop = FALSE]
    out$path <- "no_sig"
    if (nrow(sig) == 0) return(out)
    sig <- sig[order(sig[, 4], -abs(sig[, 1])), , drop = FALSE]
    out$n_sig_real <- sum(!rownames(sig) %in% nc_names)
    out$bg_sig <- any(rownames(sig) %in% nc_names)
    out$path <- "background_top"
    if (rownames(sig)[1] %in% nc_names) return(out)
    out$top_cluster <- rownames(sig)[1]
    out$glm_coef <- sig[1, 1]
    out$path <- "assigned"
    out
}

# folds = NULL draws the folds gene by gene, in the package's RNG order
run_arm <- function(gene_mt, cl, bg, lasso_int, glm_int, folds = NULL) {
    draw <- is.null(folds)
    top <- terms <- list()
    for (g in colnames(gene_mt)) {
        y <- gene_mt[, g]
        if (draw) folds[[g]] <- make_folds(y)
        tab <- tryCatch(fit_gene(y, cl, bg, folds[[g]], lasso_int, glm_int),
                        error = function(e) "fit_error")
        if (identical(tab, "fit_error")) {
            top[[g]] <- data.frame(gene = g, call_top(NULL, NULL))
            top[[g]]$path <- "fit_error"
            next
        }
        top[[g]] <- data.frame(gene = g, call_top(tab, colnames(bg)))
        if (!is.null(tab))
            terms[[g]] <- data.frame(gene = g, term = rownames(tab),
                                     estimate = tab[, 1], se = tab[, 2],
                                     p = tab[, 4], row.names = NULL)
    }
    list(top = do.call(rbind, top), terms = do.call(rbind, terms), folds = folds)
}

gene_mt <- v$gene_mt
cl <- v$cluster_mt
bg <- v$background

# check: the copy with both switches off gives the package's own result
set.seed(seed)
pub <- run_arm(gene_mt, cl, bg, FALSE, FALSE)
set.seed(seed)
pkg <- lasso_markers(gene_mt = gene_mt, cluster_mt = cl, sample_names = "sample1",
                     keep_positive = TRUE, background = bg, n_fold = n_fold)
stopifnot(identical(pub$top$top_cluster, pkg$top_result$top_cluster),
          isTRUE(all.equal(pub$top$glm_coef, pkg$top_result$glm_coef)))
cat("Check passed: copy with no intercept equals jazzPanda::lasso_markers",
    as.character(packageVersion("jazzPanda")), "\n")

res <- list()
for (b in c("bg", "nobg")) for (i in seq_len(nrow(arms))) {
    key <- paste(arms$arm[i], b, sep = ".")
    res[[key]] <- if (key == "published.bg") pub else
        run_arm(gene_mt, cl, if (b == "bg") bg else NULL,
                arms$lasso_int[i], arms$glm_int[i], pub$folds)
}

# cell-level reference: the cluster with the highest mean count per cell
cell_ref <- setNames(colnames(v$cell_mean)[max.col(v$cell_mean, ties.method = "first")],
                     rownames(v$cell_mean))

summarise_arm <- function(key) {
    t <- res[[key]]$top
    base <- res[[sub("^[^.]+", "published", key)]]$top
    a <- t$top_cluster != "NoSig"
    data.frame(model = key, n_genes = nrow(t), n_assigned = sum(a),
               n_assigned_coef_gt_0.2 = sum(t$glm_coef > 0.2),
               n_no_lasso = sum(t$path == "no_lasso"),
               n_no_sig = sum(t$path == "no_sig"),
               n_background_top = sum(t$path == "background_top"),
               n_fit_error = sum(t$path == "fit_error"),
               n_background_sig = sum(t$bg_sig),
               median_sig_real_clusters = median(t$n_sig_real),
               n_same_top_as_published = sum(t$top_cluster == base$top_cluster),
               n_top_is_cell_ref = sum(t$top_cluster[a] == cell_ref[t$gene[a]]),
               n_intercept_sig_pos = sum(t$intercept > 0 & t$intercept_p <= 0.05,
                                         na.rm = TRUE),
               median_intercept = median(t$intercept, na.rm = TRUE))
}
summary_tab <- do.call(rbind, lapply(names(res), summarise_arm))

# real-data null: each negative-control probe as a "gene", with the other
# family as the only background vector. Any cluster call is a false positive.
null_tab <- list()
for (fam in c("probe", "codeword")) {
    other <- setdiff(c("probe", "codeword"), fam)
    nm <- intersect(v[[fam]], colnames(v$nc_mt))
    nm <- nm[colSums(v$nc_mt[, nm, drop = FALSE] != 0) >= n_fold]
    if (length(nm) == 0) next
    set.seed(seed)
    folds <- NULL
    for (i in seq_len(nrow(arms))) {
        r <- run_arm(v$nc_mt[, nm, drop = FALSE], cl, bg[, other, drop = FALSE],
                     arms$lasso_int[i], arms$glm_int[i], folds)
        folds <- r$folds
        null_tab[[paste(fam, i)]] <- data.frame(
            null_family = fam, background = other, model = arms$arm[i],
            n_null = length(nm),
            n_assigned = sum(r$top$top_cluster != "NoSig"),
            # cut-offs applied downstream by get_top_mg(): package default, figures
            n_assigned_coef_gt_0.05 = sum(r$top$glm_coef > 0.05),
            n_assigned_coef_gt_0.2 = sum(r$top$glm_coef > 0.2),
            max_coef = max(r$top$glm_coef),
            n_any_sig_real_cluster = sum(r$top$n_sig_real > 0),
            n_background_top = sum(r$top$path == "background_top"),
            n_fit_error = sum(r$top$path == "fit_error"))
    }
}
null_tab <- do.call(rbind, null_tab)

# per-gene tables
top_wide <- data.frame(gene = colnames(gene_mt), cell_ref = cell_ref[colnames(gene_mt)])
for (key in names(res)) {
    top_wide[[paste0("top.", key)]] <- res[[key]]$top$top_cluster
    top_wide[[paste0("coef.", key)]] <- res[[key]]$top$glm_coef
}
top_wide$intercept.glm_intercept.bg <- res[["glm_intercept.bg"]]$top$intercept
terms_long <- do.call(rbind, lapply(names(res), function(key)
    cbind(model = key, res[[key]]$terms)))

write.csv(summary_tab, file.path(out_dir, "R1-M1_summary.csv"), row.names = FALSE)
write.csv(null_tab, file.path(out_dir, "R1-M1_null_probe_summary.csv"), row.names = FALSE)
write.csv(top_wide, file.path(out_dir, "R1-M1_top_cluster_by_model.csv"), row.names = FALSE)
write.csv(terms_long, file.path(out_dir, "R1-M1_glm_terms_long.csv"), row.names = FALSE)
writeLines(c(paste("seed:", seed), paste("n_fold:", n_fold),
             capture.output(print(v$repro_check)), capture.output(sessionInfo())),
           file.path(out_dir, "R1-M1_02_sessionInfo.txt"))
print(summary_tab)
print(null_tab)
