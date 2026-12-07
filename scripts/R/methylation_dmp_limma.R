#!/usr/bin/env Rscript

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
entrypoint <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(entrypoint), "nonrna_limma.R"))
args[["condition-column"]] <- if (is.null(args[["condition-column"]])) "condition" else args[["condition-column"]]
args[["control"]] <- if (is.null(args[["control"]])) "control" else args[["control"]]
args[["case"]] <- if (is.null(args[["case"]])) "treated" else args[["case"]]
nonrna_limma("methylation", args)
