#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

value_after <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (is.na(idx) || idx == length(args)) {
    return(default)
  }
  args[[idx + 1]]
}

counts_path <- value_after("--counts")
annotations_path <- value_after("--annotations")
gene_order_path <- value_after("--gene-order")
output_dir <- value_after("--output-dir")
species <- tolower(value_after("--species", "human"))
ref_groups_arg <- value_after("--ref-groups", "")
cutoff <- as.numeric(value_after("--cutoff", "0.1"))
ncores <- max(1L, as.integer(value_after("--ncores", "1")))
use_hmm <- tolower(value_after("--hmm", "0")) %in% c("1", "true", "yes")
min_genes <- max(10L, as.integer(value_after("--min-genes", "200")))
min_cells <- max(5L, as.integer(value_after("--min-cells", "20")))

if (is.null(counts_path) || is.null(annotations_path) || is.null(output_dir)) {
  stop("Usage: tumor_cnv_infercnv.R --counts <tsv> --annotations <tsv> --output-dir <dir> [--gene-order <tsv>] [--species human|mouse] [--ref-groups g1,g2] [--cutoff 0.1] [--ncores 1]")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
manifest_path <- file.path(output_dir, "infercnv_backend_manifest.json")

write_json <- function(path, fields) {
  escape <- function(value) {
    value <- gsub("\\\\", "\\\\\\\\", as.character(value))
    gsub('"', '\\"', value)
  }
  lines <- c("{")
  names <- names(fields)
  for (i in seq_along(fields)) {
    value <- fields[[i]]
    text <- if (is.logical(value)) {
      if (isTRUE(value)) "true" else "false"
    } else if (is.numeric(value) && length(value) == 1 && !is.na(value)) {
      as.character(value)
    } else {
      paste0('"', escape(value), '"')
    }
    comma <- if (i < length(fields)) "," else ""
    lines <- c(lines, paste0('  "', names[[i]], '": ', text, comma))
  }
  lines <- c(lines, "}")
  writeLines(lines, path)
}

build_gene_order_from_orgdb <- function(genes, species_name) {
  pkg <- if (identical(species_name, "mouse")) "org.Mm.eg.db" else "org.Hs.eg.db"
  if (!requireNamespace(pkg, quietly = TRUE) || !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop(sprintf("Gene order file absent and OrgDb package unavailable: %s", pkg))
  }
  db <- getExportedValue(pkg, pkg)
  mapped <- suppressMessages(AnnotationDbi::select(
    db,
    keys = unique(as.character(genes)),
    columns = c("CHR", "CHRLOC", "CHRLOCEND"),
    keytype = "SYMBOL"
  ))
  mapped <- mapped[!is.na(mapped$SYMBOL) & !is.na(mapped$CHR) & !is.na(mapped$CHRLOC) & !is.na(mapped$CHRLOCEND), , drop = FALSE]
  mapped$start <- pmin(abs(as.numeric(mapped$CHRLOC)), abs(as.numeric(mapped$CHRLOCEND)))
  mapped$end <- pmax(abs(as.numeric(mapped$CHRLOC)), abs(as.numeric(mapped$CHRLOCEND)))
  valid_chr <- if (identical(species_name, "mouse")) c(as.character(1:19), "X", "Y") else c(as.character(1:22), "X", "Y")
  mapped$chr_clean <- sub("^chr", "", as.character(mapped$CHR), ignore.case = TRUE)
  mapped <- mapped[mapped$chr_clean %in% valid_chr & mapped$end > mapped$start, , drop = FALSE]
  mapped <- mapped[!duplicated(mapped$SYMBOL), , drop = FALSE]
  data.frame(
    gene = as.character(mapped$SYMBOL),
    chr = paste0("chr", mapped$chr_clean),
    start = as.integer(mapped$start),
    end = as.integer(mapped$end),
    stringsAsFactors = FALSE
  )
}

chr_sort_key <- function(chr_vec) {
  clean <- sub("^chr", "", as.character(chr_vec), ignore.case = TRUE)
  out <- suppressWarnings(as.integer(clean))
  out[toupper(clean) == "X"] <- 23L
  out[toupper(clean) == "Y"] <- 24L
  out[toupper(clean) %in% c("M", "MT")] <- 25L
  out[is.na(out)] <- 99L
  out
}

tryCatch(
  {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)

    if (!requireNamespace("infercnv", quietly = TRUE)) {
      stop("infercnv package is not available")
    }
    suppressPackageStartupMessages(library(infercnv))

    counts <- read.delim(counts_path, check.names = FALSE, stringsAsFactors = FALSE)
    if (ncol(counts) < 3 || !("gene" %in% colnames(counts))) {
      stop("counts table must contain gene plus at least two cell columns")
    }
    genes <- make.unique(as.character(counts$gene))
    mat <- as.matrix(counts[, setdiff(colnames(counts), "gene"), drop = FALSE])
    storage.mode(mat) <- "numeric"
    rownames(mat) <- genes
    mat <- mat[rowSums(mat) > 0, , drop = FALSE]

    ann <- read.delim(annotations_path, header = FALSE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
    if (ncol(ann) < 2) {
      stop("annotations table must contain cell_id and cell_type columns")
    }
    ann <- ann[, 1:2, drop = FALSE]
    colnames(ann) <- c("cell_id", "cell_type")
    if (identical(ann$cell_id[[1]], "cell_id") && identical(ann$cell_type[[1]], "cell_type")) {
      ann <- ann[-1, , drop = FALSE]
    }
    ann$cell_id <- as.character(ann$cell_id)
    ann$cell_type <- as.character(ann$cell_type)
    ann$cell_type[!nzchar(ann$cell_type)] <- "unknown"

    common_cells <- intersect(colnames(mat), ann$cell_id)
    if (length(common_cells) < min_cells) {
      stop(sprintf("Too few overlapping annotated cells for inferCNV: %s", length(common_cells)))
    }
    mat <- mat[, common_cells, drop = FALSE]
    ann <- ann[match(common_cells, ann$cell_id), , drop = FALSE]

    gene_order_source <- "explicit_gene_order"
    gene_order_df <- NULL
    if (!is.null(gene_order_path) && nzchar(gene_order_path) && file.exists(gene_order_path)) {
      go <- read.delim(gene_order_path, header = FALSE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
      if (ncol(go) >= 4) {
        go <- go[, 1:4, drop = FALSE]
        colnames(go) <- c("gene", "chr", "start", "end")
        if (identical(go$gene[[1]], "gene")) {
          go <- go[-1, , drop = FALSE]
        }
        go$start <- suppressWarnings(as.integer(go$start))
        go$end <- suppressWarnings(as.integer(go$end))
        go <- go[!is.na(go$gene) & !is.na(go$chr) & !(go$chr %in% c("not_available", "NA", "")) & !is.na(go$start) & !is.na(go$end) & go$end >= go$start, , drop = FALSE]
        go <- go[!duplicated(go$gene), , drop = FALSE]
        if (nrow(go) >= min_genes && length(intersect(rownames(mat), go$gene)) >= min_genes) {
          gene_order_df <- go
        }
      }
    }
    if (is.null(gene_order_df)) {
      gene_order_source <- sprintf("orgdb:%s", species)
      gene_order_df <- build_gene_order_from_orgdb(rownames(mat), species)
    }

    common_genes <- intersect(rownames(mat), gene_order_df$gene)
    if (length(common_genes) < min_genes) {
      stop(sprintf("Too few chromosome-mapped genes for inferCNV: %s < %s", length(common_genes), min_genes))
    }
    gene_order_df <- gene_order_df[match(common_genes, gene_order_df$gene), , drop = FALSE]
    ord <- order(chr_sort_key(gene_order_df$chr), gene_order_df$start, gene_order_df$end)
    gene_order_df <- gene_order_df[ord, , drop = FALSE]
    mat <- mat[gene_order_df$gene, common_cells, drop = FALSE]

    clean_ann_path <- file.path(output_dir, "infercnv_annotations_clean.tsv")
    clean_go_path <- file.path(output_dir, "infercnv_gene_order_clean.tsv")
    write.table(ann, clean_ann_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    write.table(gene_order_df, clean_go_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

    ref_groups <- NULL
    if (!is.null(ref_groups_arg) && nzchar(ref_groups_arg)) {
      requested_refs <- trimws(unlist(strsplit(ref_groups_arg, ",", fixed = TRUE)))
      requested_refs <- requested_refs[nzchar(requested_refs)]
      group_counts <- table(ann$cell_type)
      valid_refs <- requested_refs[requested_refs %in% names(group_counts) & as.integer(group_counts[requested_refs]) >= 2L]
      non_ref_groups <- setdiff(names(group_counts), valid_refs)
      if (length(valid_refs) >= 1L && length(non_ref_groups) >= 1L) {
        ref_groups <- valid_refs
      }
    }

    work_dir <- file.path(output_dir, "infercnv_work")
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

    obj <- infercnv::CreateInfercnvObject(
      raw_counts_matrix = mat,
      annotations_file = clean_ann_path,
      delim = "\t",
      gene_order_file = clean_go_path,
      ref_group_names = ref_groups
    )

    obj <- infercnv::run(
      obj,
      cutoff = cutoff,
      out_dir = work_dir,
      cluster_by_groups = !is.null(ref_groups),
      denoise = TRUE,
      HMM = isTRUE(use_hmm),
      num_threads = ncores,
      plot_steps = FALSE,
      no_prelim_plot = TRUE,
      output_format = "png"
    )

    expr_mat <- obj@expr.data
    if (is.null(expr_mat) || nrow(expr_mat) == 0 || ncol(expr_mat) == 0) {
      stop("inferCNV returned empty expr.data")
    }
    dev_mat <- abs(as.matrix(expr_mat) - 1.0)
    cell_ids <- colnames(expr_mat)
    ann_idx <- match(cell_ids, ann$cell_id)
    cell_types <- ifelse(is.na(ann_idx), "unknown", ann$cell_type[ann_idx])
    is_ref <- if (!is.null(ref_groups)) cell_types %in% ref_groups else rep(FALSE, length(cell_ids))
    cell_summary <- data.frame(
      cell_id = cell_ids,
      cell_type = cell_types,
      is_reference = is_ref,
      mean_abs_residual_cnv = colMeans(dev_mat, na.rm = TRUE),
      cnv_sd = apply(as.matrix(expr_mat), 2, sd, na.rm = TRUE),
      max_abs_residual_cnv = apply(dev_mat, 2, max, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    write.table(cell_summary, file.path(output_dir, "infercnv_cell_cnv_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

    go_sub <- gene_order_df[match(rownames(expr_mat), gene_order_df$gene), , drop = FALSE]
    gene_summary <- data.frame(
      gene = rownames(expr_mat),
      chromosome = go_sub$chr,
      start = go_sub$start,
      end = go_sub$end,
      mean_cnv = rowMeans(as.matrix(expr_mat), na.rm = TRUE),
      sd_cnv = apply(as.matrix(expr_mat), 1, sd, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    write.table(gene_summary, file.path(output_dir, "infercnv_gene_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

    heatmap_src <- file.path(work_dir, "infercnv.png")
    if (file.exists(heatmap_src)) {
      file.copy(heatmap_src, file.path(output_dir, "infercnv_heatmap.png"), overwrite = TRUE)
    }

    versions <- data.frame(
      tool = c("infercnv", "R"),
      version = c(as.character(utils::packageVersion("infercnv")), as.character(getRversion())),
      stringsAsFactors = FALSE
    )
    write.table(versions, file.path(output_dir, "infercnv_versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write_json(
      manifest_path,
      list(
        status = "ready",
        tool = "inferCNV",
        package_version = as.character(utils::packageVersion("infercnv")),
        n_input_genes = nrow(mat),
        n_input_cells = ncol(mat),
        n_output_genes = nrow(expr_mat),
        n_threads = ncores,
        cutoff = cutoff,
        hmm = isTRUE(use_hmm),
        gene_order_source = gene_order_source,
        ref_groups = if (is.null(ref_groups)) "none_reference_free" else paste(ref_groups, collapse = ","),
        interpretation_warning = "transcriptome_inferred_CNV_not_DNA_level_CNV"
      )
    )
  },
  error = function(e) {
    write_json(
      manifest_path,
      list(
        status = "failed",
        tool = "inferCNV",
        error = conditionMessage(e),
        interpretation_warning = "transcriptome_inferred_CNV_not_DNA_level_CNV"
      )
    )
    message(sprintf("inferCNV backend failed: %s", conditionMessage(e)))
    quit(save = "no", status = 1)
  }
)
