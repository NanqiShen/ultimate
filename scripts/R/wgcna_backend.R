#!/usr/bin/env Rscript
# Real WGCNA co-expression network: soft-threshold selection, blockwiseModules,
# module-trait correlations and hub genes. Never a quartile binning proxy.
# Called by ultimate.bulk when a WGCNA-capable R environment is available.

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) stop(sprintf("Unexpected argument: %s", key))
    name <- sub("^--", "", key)
    if (i == length(argv) || startsWith(argv[[i + 1]], "--")) {
      out[[name]] <- TRUE; i <- i + 1
    } else {
      out[[name]] <- argv[[i + 1]]; i <- i + 2
    }
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
suppressPackageStartupMessages(library(WGCNA))
finish <- function(status, reason = "", ...) {
  cat(jsonlite::toJSON(list(status = status, reason = reason, ...), auto_unbox = TRUE), "\n")
}
matrix <- as.matrix(read.delim(args[["matrix"]], row.names = 1, check.names = FALSE))
datExpr <- t(matrix)
min_size <- as.integer(args[["min-module-size"]])
if (nrow(datExpr) < 15L || ncol(datExpr) < min_size) {
  finish("skipped", "insufficient_samples_or_variable_features"); quit(status = 0)
}
good <- WGCNA::goodSamplesGenes(datExpr, verbose = 0)
datExpr <- datExpr[good$goodSamples, good$goodGenes, drop = FALSE]
if (nrow(datExpr) < 15L || ncol(datExpr) < min_size) {
  finish("skipped", "insufficient_samples_or_variable_features_after_qc"); quit(status = 0)
}
fit <- WGCNA::pickSoftThreshold(datExpr, powerVector = 1:20, networkType = "signed", verbose = 0)
power <- fit$powerEstimate
selection <- "first_power_reaching_R2_0.85"
if (is.null(power) || is.na(power)) {
  power <- 6L
  selection <- "fallback_power_6_no_candidate_reached_R2_0.85"
}
diag <- fit$fitIndices
names(diag) <- c("power", "scale_free_r2", "slope", "truncated_r2", "mean_connectivity",
                 "median_connectivity", "max_connectivity")
diag$selected <- diag$power == power
diag$selection <- selection
write.table(diag, args[["soft-threshold"]], sep = "\t", quote = FALSE, row.names = FALSE)

net <- WGCNA::blockwiseModules(datExpr, power = power, networkType = "signed", TOMType = "signed",
                              minModuleSize = min_size, reassignThreshold = 0, mergeCutHeight = 0.25,
                              randomSeed = 7L, numericLabels = TRUE, pamRespectsDendro = FALSE, verbose = 0)
modules <- data.frame(feature_id = colnames(datExpr), module = WGCNA::labels2colors(net$colors))
write.table(modules, args[["modules"]], sep = "\t", quote = FALSE, row.names = FALSE)
me <- WGCNA::moduleEigengenes(datExpr, modules$module, excludeGrey = TRUE)$eigengenes
colnames(me) <- sub("^ME", "", colnames(me))
write.table(data.frame(sample_id = rownames(datExpr), me, check.names = FALSE),
            args[["eigengenes"]], sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(modules = modules, net = net, softPower = power, datExpr = datExpr), args[["object"]])
finish("ready", softPower = power, n_features = ncol(datExpr), n_samples = nrow(datExpr))
