# Shared local-matrix limma workflow for protein abundance and probe methylation.
nonrna_limma <- function(modality, args) {
  fail <- function(reason) {
    cat(jsonlite::toJSON(list(status = "skipped", reason = reason), auto_unbox = TRUE), "\n")
    quit(status = 0)
  }
  write_tsv <- function(frame, file) {
    if (!is.null(file)) write.table(frame, file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  options <- if (is.null(args[["options"]])) list() else jsonlite::fromJSON(args[["options"]])
  condition <- args[["condition-column"]]
  control <- args[["control"]]
  case <- args[["case"]]
  mat <- as.matrix(read.delim(args[["matrix"]], row.names = 1, check.names = FALSE))
  samples <- read.delim(args[["samples"]], check.names = FALSE,
                        colClasses = c(sample_id = "character"), na.strings = c("", "NA"))
  if (!condition %in% colnames(samples)) fail("missing_condition_column")
  if (anyDuplicated(samples$sample_id)) fail("duplicate_sample_id")
  samples <- samples[match(colnames(mat), samples$sample_id), , drop = FALSE]
  grp <- samples[[condition]]
  use <- !is.na(grp) & grp %in% c(control, case)
  samples <- samples[use, , drop = FALSE]
  grp <- grp[use]
  mat <- mat[, use, drop = FALSE]
  control_cols <- grp == control
  case_cols <- grp == case
  if (min(sum(control_cols), sum(case_cols)) < 2) fail("insufficient_biological_replicates")

  # Build a numeric design directly. The second coefficient is case minus control.
  design <- cbind(intercept = 1, case_effect = as.numeric(case_cols))
  covariates <- unique(c(options$batch_column, options$covariates, options$block_column))
  covariate_log <- data.frame(column = character(), role = character(), status = character(),
                              reason = character(), design_terms = character())
  block <- NULL
  for (column in covariates) {
    role <- if (column %in% options$block_column) "block" else
            if (column %in% options$batch_column) "batch" else "covariate"
    value <- samples[[column]]
    reason <- ""
    terms <- character()
    if (is.null(value)) {
      reason <- "missing_column"
    } else if (anyNA(value) || any(!nzchar(trimws(as.character(value))))) {
      reason <- "missing_values"
    } else if (length(unique(value)) < 2L) {
      reason <- "zero_variance"
    } else if (role == "block") {
      block <- factor(value)
      if (!any(table(block) > 1L)) reason <- "no_repeated_blocks"
    } else {
      candidate <- if (is.numeric(value) && role == "covariate") {
        matrix(as.numeric(scale(value)), ncol = 1)
      } else {
        model.matrix(~ factor(value))[, -1, drop = FALSE]
      }
      terms <- paste0("adjustment_", ncol(design) + seq_len(ncol(candidate)))
      colnames(candidate) <- terms
      combined <- cbind(design, candidate)
      if (qr(combined)$rank < ncol(combined)) {
        reason <- "collinear"
      } else if (nrow(combined) - ncol(combined) < 1L) {
        reason <- "insufficient_residual_df"
      } else {
        design <- combined
      }
    }
    covariate_log <- rbind(covariate_log, data.frame(
      column = column, role = role, status = if (nzchar(reason)) "skipped" else "included",
      reason = reason, design_terms = paste(terms, collapse = ",")))
  }
  write_tsv(covariate_log, args[["design-log"]])
  if (any(covariate_log$status == "skipped")) {
    fail(paste0("invalid_design:", paste(unique(covariate_log$reason[covariate_log$status == "skipped"]), collapse = ",")))
  }

  valid_control <- rowSums(is.finite(mat[, control_cols, drop = FALSE]))
  valid_case <- rowSums(is.finite(mat[, case_cols, drop = FALSE]))
  min_fraction <- if (is.null(options$min_valid_fraction_per_group)) 0 else options$min_valid_fraction_per_group
  observed <- is.finite(mat)
  testable <- valid_control >= max(2, ceiling(min_fraction * sum(control_cols))) &
              valid_case >= max(2, ceiling(min_fraction * sum(case_cols)))
  estimable <- vapply(seq_len(nrow(mat)), function(i) {
    selected <- design[observed[i, ], , drop = FALSE]
    nrow(selected) > ncol(selected) && qr(selected)$rank == ncol(selected)
  }, logical(1))
  exclusions <- data.frame(
    feature_id = rownames(mat), n_valid_control = valid_control, n_valid_case = valid_case,
    reason = ifelse(!testable, "insufficient_observations_per_group",
                    ifelse(!estimable, "insufficient_observed_design_rank_or_df", "")))
  write_tsv(exclusions[nzchar(exclusions$reason), ], args[["exclusions"]])
  keep <- testable & estimable
  if (!any(keep)) fail("no_estimable_features")
  mat <- mat[keep, , drop = FALSE]
  missing <- !is.finite(mat)

  beta <- mat
  if (modality == "methylation") {
    if (any(mat < 0 | mat > 1, na.rm = TRUE)) fail("invalid_beta_range")
    clipped <- pmax(pmin(mat, 1 - 1e-4), 1e-4)
    mat <- log2(clipped / (1 - clipped))
  }
  fit_model <- function(values) {
    correlation <- NULL
    if (!is.null(block)) {
      if (!requireNamespace("statmod", quietly = TRUE)) fail("dependency_missing:statmod")
      correlation <- tryCatch(limma::duplicateCorrelation(values, design, block = block)$consensus.correlation,
                              error = function(e) NA_real_)
      if (!is.finite(correlation)) fail("duplicate_correlation_not_estimable")
    }
    fit <- limma::lmFit(values, design, block = block, correlation = correlation)
    fit2 <- tryCatch(limma::eBayes(fit, trend = TRUE, robust = TRUE), error = function(e) NULL)
    mode <- "trend_robust"
    if (is.null(fit2)) {
      mode <- "trend_nonrobust"
      fit2 <- tryCatch(limma::eBayes(fit, trend = TRUE), error = function(e) NULL)
    }
    if (is.null(fit2)) fail("empirical_bayes_not_estimable")
    table <- limma::topTable(fit2, coef = 2L, number = Inf, sort.by = "none")
    list(table = table, fit = fit2, mode = mode, correlation = correlation)
  }
  primary <- fit_model(mat)
  imputation <- if (is.null(options$imputation)) "none" else options$imputation
  result <- primary
  if (imputation != "none" && any(missing)) {
    if (imputation == "minprob") {
      set.seed(options$imputation_seed)
      spread <- apply(mat, 2, sd, na.rm = TRUE)
      center <- colMeans(mat, na.rm = TRUE)
      if (any(!is.finite(spread) | spread <= 0)) fail("minprob_distribution_not_estimable")
      imputed <- mat
      for (j in seq_len(ncol(mat))) {
        imputed[missing[, j], j] <- rnorm(sum(missing[, j]),
          center[j] - options$minprob_shift * spread[j], options$minprob_width * spread[j])
      }
    } else if (imputation == "knn") {
      if (!requireNamespace("impute", quietly = TRUE)) fail("dependency_missing:impute")
      if (nrow(mat) < 2L) fail("insufficient_features_for_knn")
      imputed <- tryCatch(impute::impute.knn(mat, k = min(10L, nrow(mat) - 1L),
                                            rng.seed = options$imputation_seed)$data,
                          error = function(e) NULL)
      if (is.null(imputed) || any(!is.finite(imputed))) fail("knn_imputation_failed")
    } else {
      fail("unsupported_imputation")
    }
    result <- fit_model(imputed)
  }
  res <- result$table
  ids <- rownames(res)
  res$n_valid_control <- unname(valid_control[ids])
  res$n_valid_case <- unname(valid_case[ids])
  res$ebayes_mode <- result$mode
  res$padj <- res$adj.P.Val
  if (modality == "proteomics") {
    res$feature_id <- ids
    res$log2FC <- res$logFC
    res$imputed_fraction <- if (imputation == "none") 0 else rowMeans(missing)[ids]
    res$method <- "limma::lmFit+eBayes (R)"
    if (imputation != "none") {
      ref <- primary$table[ids, ]
      write_tsv(data.frame(feature_id = ids, logFC_observed = ref$logFC, padj_observed = ref$adj.P.Val,
                           logFC_imputed = res$logFC, padj_imputed = res$padj,
                           observed_ebayes_mode = primary$mode, imputed_ebayes_mode = result$mode,
                           imputed_fraction = res$imputed_fraction), args[["sensitivity"]])
    }
  } else {
    res$region_id <- ids
    res$probe_id <- ids
    res$m_value_delta <- res$logFC
    res$mean_beta_control <- rowMeans(beta[ids, control_cols, drop = FALSE], na.rm = TRUE)
    res$mean_beta_case <- rowMeans(beta[ids, case_cols, drop = FALSE], na.rm = TRUE)
    res$beta_delta <- res$mean_beta_case - res$mean_beta_control
    res$method <- "limma::Mvalue_lmFit+eBayes (R)"
  }
  write_tsv(res, args[["output"]])
  saveRDS(list(results = res, fit = result$fit, observed_fit = primary$fit, design = design,
               block_correlation = result$correlation), args[["object"]])
  cat(jsonlite::toJSON(list(status = "ready", ebayes_mode = result$mode, imputation = imputation,
      limma_version = as.character(packageVersion("limma")), block_correlation = result$correlation),
      auto_unbox = TRUE, null = "null"), "\n")
}
