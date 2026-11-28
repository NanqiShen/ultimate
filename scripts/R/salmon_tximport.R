#!/usr/bin/env Rscript

parse_args <- function(argv) {
  out <- list()
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) {
      stop(sprintf("Unexpected argument: %s", key))
    }
    name <- sub("^--", "", key)
    if (i == length(argv) || startsWith(argv[[i + 1L]], "--")) {
      out[[name]] <- TRUE
      i <- i + 1L
    } else {
      out[[name]] <- argv[[i + 1L]]
      i <- i + 2L
    }
  }
  out
}

value_or <- function(x, default = NULL) {
  if (is.null(x) || (is.character(x) && !nzchar(x))) default else x
}

parse_gtf_tx2gene <- function(gtf_path, prefer_symbol = TRUE) {
  con <- if (grepl("\\.gz$", gtf_path, ignore.case = TRUE)) gzfile(gtf_path, open = "rt") else file(gtf_path, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!startsWith(lines, "#") & nzchar(lines)]
  if (length(lines) == 0L) {
    stop(sprintf("Empty GTF file: %s", gtf_path))
  }
  fields <- strsplit(lines, "\t", fixed = TRUE)
  valid_len <- vapply(fields, function(parts) length(parts) >= 9L, logical(1))
  fields <- fields[valid_len]
  feat_type <- vapply(fields, `[[`, character(1), 3L)
  keep <- feat_type %in% c("transcript", "exon")
  if (any(keep)) {
    fields <- fields[keep]
  }
  attrs <- vapply(fields, `[[`, character(1), 9L)
  extract_attr <- function(key) {
    pat_check <- paste0('\\b', key, '\\s+"([^"]+)"')
    pat_sub <- paste0('.*\\b', key, '\\s+"([^"]+)".*')
    hit <- grepl(pat_check, attrs, perl = TRUE)
    out <- rep(NA_character_, length(attrs))
    if (any(hit)) {
      out[hit] <- sub(pat_sub, "\\1", attrs[hit], perl = TRUE)
    }
    out
  }
  tx_id <- extract_attr("transcript_id")
  gene_id <- extract_attr("gene_id")
  gene_name <- extract_attr("gene_name")
  if (prefer_symbol) {
    target_gene <- ifelse(!is.na(gene_name) & nzchar(gene_name), gene_name, gene_id)
  } else {
    target_gene <- ifelse(!is.na(gene_id) & nzchar(gene_id), gene_id, gene_name)
  }
  keep_rows <- !is.na(tx_id) & nzchar(tx_id) & !is.na(target_gene) & nzchar(target_gene)
  if (!any(keep_rows)) {
    stop(sprintf("No transcript_id/gene_id pairs parsed from GTF: %s", gtf_path))
  }
  df <- data.frame(
    TXNAME = as.character(tx_id[keep_rows]),
    GENEID = as.character(target_gene[keep_rows]),
    stringsAsFactors = FALSE
  )
  df[!duplicated(df$TXNAME), , drop = FALSE]
}

read_tx2gene_tsv <- function(path) {
  df <- utils::read.delim(path, header = FALSE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(df) < 2L) {
    stop(sprintf("tx2gene table requires at least two columns: %s", path))
  }
  df <- df[, 1:2, drop = FALSE]
  colnames(df) <- c("TXNAME", "GENEID")
  first_a <- tolower(trimws(as.character(df$TXNAME[[1L]])))
  first_b <- tolower(trimws(as.character(df$GENEID[[1L]])))
  if (first_a %in% c("txname", "transcript_id", "transcript", "target_id") && first_b %in% c("geneid", "gene_id", "gene", "gene_name", "symbol")) {
    df <- df[-1L, , drop = FALSE]
  }
  df <- df[!is.na(df$TXNAME) & nzchar(df$TXNAME) & !is.na(df$GENEID) & nzchar(df$GENEID), , drop = FALSE]
  df[!duplicated(df$TXNAME), , drop = FALSE]
}

discover_quant_files <- function(quant_files_tsv, quant_dir) {
  if (!is.null(quant_files_tsv) && nzchar(quant_files_tsv)) {
    tbl <- utils::read.delim(quant_files_tsv, header = FALSE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
    if (ncol(tbl) < 2L) {
      stop(sprintf("quant-files TSV must contain sample_id and quant.sf path: %s", quant_files_tsv))
    }
    if (tolower(trimws(as.character(tbl[[1L]][[1L]]))) %in% c("sample_id", "sample")) {
      tbl <- tbl[-1L, , drop = FALSE]
    }
    return(stats::setNames(as.character(tbl[[2L]]), as.character(tbl[[1L]])))
  }
  if (!is.null(quant_dir) && nzchar(quant_dir)) {
    candidates <- sort(Sys.glob(file.path(quant_dir, "*", "quant.sf")))
    if (length(candidates) == 0L && file.exists(file.path(quant_dir, "quant.sf"))) {
      candidates <- file.path(quant_dir, "quant.sf")
    }
    if (length(candidates) == 0L) {
      stop(sprintf("No quant.sf found under %s", quant_dir))
    }
    sample_names <- basename(dirname(candidates))
    return(stats::setNames(candidates, sample_names))
  }
  stop("Either --quant-files or --quant-dir is required")
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
quant_files_arg <- value_or(args[["quant-files"]])
quant_dir_arg <- value_or(args[["quant-dir"]])
tx2gene_arg <- value_or(args[["tx2gene"]])
gtf_arg <- value_or(args[["gtf"]])
output_dir <- value_or(args[["output-dir"]])
counts_from_abundance <- value_or(args[["counts-from-abundance"]], "no")
prefer_symbol <- !identical(tolower(as.character(value_or(args[["prefer-symbol"]], "1"))), "0") &&
  !identical(tolower(as.character(value_or(args[["prefer-symbol"]], "1"))), "false")

if (is.null(output_dir)) {
  stop("Usage: salmon_tximport.R (--quant-files <tsv> | --quant-dir <dir>) (--tx2gene <tsv> | --gtf <gtf>) --output-dir <dir>")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
manifest_path <- file.path(output_dir, "tximport_manifest.json")

tryCatch(
  {
    if (!requireNamespace("tximport", quietly = TRUE)) {
      stop("dependency_missing:tximport")
    }
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      stop("dependency_missing:jsonlite")
    }
    suppressPackageStartupMessages(library(tximport))

    files <- discover_quant_files(quant_files_arg, quant_dir_arg)
    missing_files <- files[!file.exists(files)]
    if (length(missing_files) > 0L) {
      stop(sprintf("Missing quant.sf files: %s", paste(missing_files, collapse = ", ")))
    }

    tx2gene <- NULL
    tx2gene_source <- ""
    if (!is.null(tx2gene_arg) && file.exists(tx2gene_arg)) {
      tx2gene <- read_tx2gene_tsv(tx2gene_arg)
      tx2gene_source <- paste0("tx2gene:", normalizePath(tx2gene_arg, mustWork = FALSE))
    } else if (!is.null(gtf_arg) && file.exists(gtf_arg)) {
      tx2gene <- parse_gtf_tx2gene(gtf_arg, prefer_symbol = prefer_symbol)
      tx2gene_source <- paste0("gtf:", normalizePath(gtf_arg, mustWork = FALSE))
    } else {
      stop("missing_tx2gene_or_gtf")
    }

    # Check whether transcript names carry version suffix (strip safely when needed)
    first_sf <- utils::read.delim(files[[1L]], sep = "\t", nrows = 50L, stringsAsFactors = FALSE)
    ignore_tx_ver <- any(grepl("\\.\\d+$", first_sf$Name)) && !any(grepl("\\.\\d+$", head(tx2gene$TXNAME, 50L)))
    if (ignore_tx_ver) {
      tx2gene_clean <- tx2gene
      tx2gene_clean$TXNAME <- sub("\\.\\d+$", "", tx2gene_clean$TXNAME)
      tx2gene_clean <- tx2gene_clean[!duplicated(tx2gene_clean$TXNAME), , drop = FALSE]
    } else {
      tx2gene_clean <- tx2gene
    }

    txi <- tximport::tximport(
      files = files,
      type = "salmon",
      tx2gene = tx2gene_clean,
      countsFromAbundance = counts_from_abundance,
      ignoreTxVersion = ignore_tx_ver
    )

    write_matrix_tsv <- function(mat, path, round_int = FALSE) {
      m <- as.matrix(mat)
      if (round_int) {
        m <- round(m)
        storage.mode(m) <- "integer"
      }
      df <- cbind(data.frame(feature_id = rownames(m), stringsAsFactors = FALSE), as.data.frame(m, check.names = FALSE))
      utils::write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE)
    }

    tx2gene_out <- file.path(output_dir, "tx2gene.tsv")
    counts_gene_out <- file.path(output_dir, "counts_gene.tsv")
    counts_raw_out <- file.path(output_dir, "counts_gene_raw.tsv")
    tpm_out <- file.path(output_dir, "tpm_gene.tsv")
    length_out <- file.path(output_dir, "length_gene.tsv")
    rds_out <- file.path(output_dir, "tximport_object.rds")
    versions_out <- file.path(output_dir, "tximport_versions.tsv")

    utils::write.table(tx2gene_clean, file = tx2gene_out, sep = "\t", quote = FALSE, row.names = FALSE)
    write_matrix_tsv(txi$counts, counts_gene_out, round_int = TRUE)
    write_matrix_tsv(txi$counts, counts_raw_out, round_int = FALSE)
    write_matrix_tsv(txi$abundance, tpm_out, round_int = FALSE)
    write_matrix_tsv(txi$length, length_out, round_int = FALSE)
    saveRDS(txi, rds_out)

    versions <- data.frame(
      package = c("tximport", "jsonlite", "R"),
      version = c(
        as.character(utils::packageVersion("tximport")),
        as.character(utils::packageVersion("jsonlite")),
        as.character(getRversion())
      ),
      stringsAsFactors = FALSE
    )
    utils::write.table(versions, file = versions_out, sep = "\t", quote = FALSE, row.names = FALSE)

    manifest <- list(
      backend_id = "rnaseq.upstream.salmon_tximport",
      status = "ready",
      counts_from_abundance = counts_from_abundance,
      ignore_tx_version = ignore_tx_ver,
      tx2gene_source = tx2gene_source,
      n_samples = ncol(txi$counts),
      n_genes = nrow(txi$counts),
      n_tx2gene_rows = nrow(tx2gene_clean),
      samples = colnames(txi$counts),
      artifacts = list(
        counts_gene = counts_gene_out,
        counts_gene_raw = counts_raw_out,
        tpm_gene = tpm_out,
        length_gene = length_out,
        tx2gene = tx2gene_out,
        tximport_rds = rds_out,
        tximport_versions = versions_out
      ),
      interpretation_warning = "tximport aggregates transcript abundances/counts to gene level with effective-length tracking; biological replicate DE still requires DESeq2/edgeR."
    )
    jsonlite::write_json(manifest, manifest_path, pretty = TRUE, auto_unbox = TRUE)
    cat(jsonlite::toJSON(manifest, auto_unbox = TRUE), "\n")
  },
  error = function(e) {
    err_payload <- list(
      backend_id = "rnaseq.upstream.salmon_tximport",
      status = "failed",
      error = conditionMessage(e)
    )
    if (requireNamespace("jsonlite", quietly = TRUE)) {
      jsonlite::write_json(err_payload, manifest_path, pretty = TRUE, auto_unbox = TRUE)
    }
    message(sprintf("salmon_tximport failed: %s", conditionMessage(e)))
    quit(save = "no", status = 1L)
  }
)
