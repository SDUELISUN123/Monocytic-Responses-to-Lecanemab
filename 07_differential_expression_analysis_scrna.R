# Pseudobulk differential expression in the scRNA cohort.
library(Seurat)
library(tidyverse)
library(ggpubr)
library(qs)

# Pseudobulk differential expression
pseudobulk_de <- function(
    seurat.object,
    group,
    group_name,
    celltype,
    logfc = 1,
    p.adust = "BH",
    dir = NULL,
    cols = c("blue", "grey50", "red"),
    pt.size = 1,
    top_n_label = 10,
    sample_id = "orig.ident",
    assay = "RNA",
    method = c(
      "edgeR-LRT", "edgeR-QLF", "limma-trend",
      "DESeq2-LRT", "DESeq2-Wald", "limma-voom"
    ),
    batch,
    protein_coding_only = TRUE,
    exclude_prefixes = FALSE,
    gene_annotation = NULL
) {

  method_choices <- c(
    "edgeR-LRT", "edgeR-QLF", "limma-trend",
    "DESeq2-LRT", "DESeq2-Wald", "limma-voom"
  )
  method <- match.arg(trimws(method), choices = method_choices)

  required_packages <- c(
    "Seurat", "SeuratObject", "Matrix", "ggplot2", "ggrepel", "dplyr"
  )
  if (method %in% c("edgeR-LRT", "edgeR-QLF")) {
    required_packages <- c(required_packages, "edgeR")
  }
  if (method %in% c("limma-trend", "limma-voom")) {
    required_packages <- c(required_packages, "edgeR", "limma")
  }
  if (method %in% c("DESeq2-LRT", "DESeq2-Wald")) {
    required_packages <- c(required_packages, "DESeq2")
  }
  required_packages <- unique(required_packages)
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages) > 0) {
    stop(
      "Please install the following packages first: ",
      paste(missing_packages, collapse = ", "),
      call. = FALSE
    )
  }

  if (!inherits(seurat.object, "Seurat")) {
    stop("'seurat.object' must be a Seurat object.", call. = FALSE)
  }
  if (!is.character(group) || length(group) != 1) {
    stop("'group' must be one metadata column name.", call. = FALSE)
  }
  if (!is.character(group_name) || length(group_name) != 2) {
    stop("'group_name' must be c(control, disease).", call. = FALSE)
  }
  if (!is.character(celltype) || length(celltype) != 1) {
    stop("'celltype' must be one metadata column name.", call. = FALSE)
  }
  if (!is.character(sample_id) || length(sample_id) != 1) {
    stop("'sample_id' must be one metadata column name.", call. = FALSE)
  }
  if (missing(batch) || !is.character(batch) || length(batch) != 1) {
    stop("'batch' must be one metadata column name.", call. = FALSE)
  }
  if (!is.numeric(logfc) || length(logfc) != 1 || logfc < 0) {
    stop("'logfc' must be one non-negative number.", call. = FALSE)
  }
  if (!p.adust %in% stats::p.adjust.methods) {
    stop(
      "'p.adust' must be one of: ",
      paste(stats::p.adjust.methods, collapse = ", "),
      call. = FALSE
    )
  }
  if (!is.character(cols) || length(cols) != 3) {
    stop("'cols' must contain three colors.", call. = FALSE)
  }
  if (
    !is.numeric(top_n_label) ||
    length(top_n_label) != 1 ||
    is.na(top_n_label) ||
    top_n_label < 0 ||
    top_n_label != floor(top_n_label)
  ) {
    stop("'top_n_label' must be one non-negative integer.", call. = FALSE)
  }

  metadata <- seurat.object[[]]
  required_columns <- c(group, celltype, sample_id, batch)
  missing_columns <- setdiff(required_columns, colnames(metadata))
  if (length(missing_columns) > 0) {
    stop(
      "The following metadata columns were not found: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  if (!assay %in% Seurat::Assays(seurat.object)) {
    stop("Assay '", assay, "' was not found.", call. = FALSE)
  }

  control_group <- as.character(group_name[1])
  disease_group <- as.character(group_name[2])
  alpha <- 0.05
  if (!all(group_name %in% unique(as.character(metadata[[group]])))) {
    stop("Not all values in 'group_name' occur in metadata.", call. = FALSE)
  }

  if (is.null(dir)) {
    output_dir <- getwd()
  } else {
    if (!is.character(dir) || length(dir) != 1 || !nzchar(dir)) {
      stop("'dir' must be NULL or one non-empty folder name.", call. = FALSE)
    }
    output_dir <- file.path(getwd(), dir)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  count_layers <- SeuratObject::Layers(
    object = seurat.object[[assay]], search = "^counts($|\\.)"
  )
  if (length(count_layers) == 0) {
    stop(
      "No counts layer was found in assay '", assay, "'. Available layers: ",
      paste(SeuratObject::Layers(seurat.object[[assay]]), collapse = ", "),
      call. = FALSE
    )
  }
  if (length(count_layers) > 1) {
    seurat.object <- SeuratObject::JoinLayers(
      object = seurat.object,
      assay = assay,
      layers = count_layers,
      new = "counts"
    )
    count_layer <- "counts"
  } else {
    count_layer <- count_layers[1]
  }
  counts <- SeuratObject::LayerData(
    object = seurat.object, assay = assay, layer = count_layer
  )

  original_genes <- rownames(counts)
  keep_genes <- original_genes

  if (protein_coding_only) {
    if (is.null(gene_annotation)) {

      cache_file <- file.path(output_dir, "Ensembl_gene_biotype_cache.rds")
      if (file.exists(cache_file)) {
        gene_annotation <- readRDS(cache_file)
      } else if (requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE) &&
                 requireNamespace("ensembldb", quietly = TRUE)) {
        edb <- EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86
        a <- as.data.frame(ensembldb::genes(
          edb,
          columns = c("gene_id", "gene_name", "gene_biotype"),
          return.type = "DataFrame"
        ))
        gene_annotation <- unique(data.frame(
          ensembl_gene_id = as.character(a$gene_id),
          hgnc_symbol = as.character(a$gene_name),
          gene_biotype = as.character(a$gene_biotype),
          stringsAsFactors = FALSE
        ))
        saveRDS(gene_annotation, cache_file)
      } else {
        stop(
          "No local protein-coding annotation found. Install once with ",
          "BiocManager::install(c('EnsDb.Hsapiens.v86', 'ensembldb')) ",
          "and rerun; or pass a local data.frame via gene_annotation ",
          "with columns gene and gene_biotype. No biomaRt network query is attempted.",
          call. = FALSE
        )
      }
    }

    if (all(c("gene", "gene_biotype") %in% names(gene_annotation))) {
      annotation_gene <- as.character(gene_annotation$gene)
    } else if (all(c("ensembl_gene_id", "hgnc_symbol", "gene_biotype") %in%
                   names(gene_annotation))) {

      ens_ids <- grepl("^ENSG[0-9]+(\\.[0-9]+)?$", original_genes)
      use_ens <- mean(ens_ids) > 0.5
      annotation_gene <- if (use_ens) {
        as.character(gene_annotation$ensembl_gene_id)
      } else {
        as.character(gene_annotation$hgnc_symbol)
      }
    } else {
      stop("gene_annotation needs either gene + gene_biotype or ",
           "ensembl_gene_id + hgnc_symbol + gene_biotype.")
    }

    protein_genes <- unique(annotation_gene[
      !is.na(gene_annotation$gene_biotype) &
        gene_annotation$gene_biotype == "protein_coding" &
        !is.na(annotation_gene) & nzchar(annotation_gene)
    ])

    gene_match_keys <- sub("\\.[0-9]+$", "", original_genes)
    keep_genes <- original_genes[gene_match_keys %in% protein_genes]
    if (!length(keep_genes)) {
      stop("No protein-coding genes matched; check gene ID type and ",
           "annotation version (human HGNC symbols or Ensembl ENSG IDs).")
    }
  }

  if (exclude_prefixes) {
    keep_genes <- keep_genes[
      !grepl("^(MT-|MTRN|RPS|RPL|HSP|HBB|HBA|ATP|PF4|TUBB1|HIST)", keep_genes)
    ]
  }
  if (!length(keep_genes)) stop("No genes remain after filtering.")
  counts <- counts[keep_genes, , drop = FALSE]

  if (ncol(counts) != nrow(metadata)) {
    metadata <- metadata[colnames(counts), , drop = FALSE]
  }
  if (!identical(colnames(counts), rownames(metadata))) {
    common_cells <- intersect(colnames(counts), rownames(metadata))
    counts <- counts[, common_cells, drop = FALSE]
    metadata <- metadata[common_cells, , drop = FALSE]
  }

  keep_cells <- !is.na(metadata[[group]]) &
    !is.na(metadata[[celltype]]) &
    !is.na(metadata[[sample_id]]) &
    !is.na(metadata[[batch]]) &
    as.character(metadata[[group]]) %in% group_name
  metadata <- metadata[keep_cells, , drop = FALSE]
  counts <- counts[, rownames(metadata), drop = FALSE]
  if (ncol(counts) == 0) {
    stop("No cells remained after filtering the two groups.", call. = FALSE)
  }

  sample_design_check <- unique(data.frame(
    sample_id = as.character(metadata[[sample_id]]),
    group_id = as.character(metadata[[group]]),
    batch_id = as.character(metadata[[batch]]),
    stringsAsFactors = FALSE
  ))
  duplicated_samples <- names(which(table(sample_design_check$sample_id) > 1))
  if (length(duplicated_samples) > 0) {
    stop(
      "These sample IDs map to more than one group or batch: ",
      paste(duplicated_samples, collapse = ", "),
      call. = FALSE
    )
  }

  celltype_levels <- unique(as.character(metadata[[celltype]]))
  all_results <- list()
  deg_summary <- list()

  down_label <- paste0(disease_group, " Down-reg")
  notsig_label <- "Not significant"
  up_label <- paste0(disease_group, " Up-reg")
  direction_levels <- c(down_label, notsig_label, up_label)
  volcano_colors <- stats::setNames(cols, direction_levels)

  sanitize_filename <- function(x) {
    x <- gsub("[\\\\/:*?\"<>|]", "_", x)
    gsub("[[:space:]]+", "_", x)
  }

# Statistical models
  run_de_method <- function(count_matrix, sample_metadata, selected_method) {
    result_df <- data.frame(
      gene = rownames(count_matrix),
      baseMean = rowMeans(count_matrix),
      logFC = NA_real_,
      lfcSE = NA_real_,
      stat = NA_real_,
      p = NA_real_,
      stringsAsFactors = FALSE
    )
    has_multiple_batches <- nlevels(sample_metadata$batch_id) > 1

    if (has_multiple_batches) {
      full_formula <- ~ batch_id + group_id
      reduced_formula <- ~ batch_id
    } else {
      full_formula <- ~ group_id
      reduced_formula <- ~ 1
    }

    design <- stats::model.matrix(full_formula, data = sample_metadata)
    coefficient <- grep("^group_id", colnames(design))

    if (length(coefficient) != 1) {
      stop(
        "The disease-group coefficient could not be identified in the design matrix.",
        call. = FALSE
      )
    }

    if (selected_method %in% c(
      "edgeR-LRT", "edgeR-QLF", "limma-trend", "limma-voom"
    )) {
      dge <- edgeR::DGEList(counts = count_matrix)
      keep_gene <- edgeR::filterByExpr(dge, design = design)
      if (!any(keep_gene)) {
        stop("No genes passed edgeR::filterByExpr().", call. = FALSE)
      }
      dge_test <- dge[keep_gene, , keep.lib.sizes = FALSE]
      dge_test <- edgeR::calcNormFactors(dge_test)
    }

    if (selected_method == "edgeR-LRT") {
      dge_test <- edgeR::estimateDisp(dge_test, design)
      fit <- edgeR::glmFit(dge_test, design)
      test <- edgeR::glmLRT(fit, coef = coefficient)
      tab <- edgeR::topTags(test, n = Inf, sort.by = "none")$table
      idx <- match(rownames(tab), result_df$gene)
      result_df$logFC[idx] <- tab$logFC
      result_df$stat[idx] <- tab$LR
      result_df$p[idx] <- tab$PValue
    }

    if (selected_method == "edgeR-QLF") {
      dge_test <- edgeR::estimateDisp(dge_test, design)
      fit <- edgeR::glmQLFit(dge_test, design)
      test <- edgeR::glmQLFTest(fit, coef = coefficient)
      tab <- edgeR::topTags(test, n = Inf, sort.by = "none")$table
      idx <- match(rownames(tab), result_df$gene)
      result_df$logFC[idx] <- tab$logFC
      result_df$stat[idx] <- tab$F
      result_df$p[idx] <- tab$PValue
    }

    if (selected_method == "limma-trend") {
      log_cpm <- edgeR::cpm(dge_test, log = TRUE, prior.count = 2)
      fit <- limma::lmFit(log_cpm, design)
      fit <- limma::eBayes(fit, trend = TRUE)
      tab <- limma::topTable(
        fit, coef = coefficient, number = Inf, sort.by = "none"
      )
      idx <- match(rownames(tab), result_df$gene)
      result_df$logFC[idx] <- tab$logFC
      result_df$lfcSE[idx] <-
        fit$stdev.unscaled[, coefficient] * sqrt(fit$s2.post)
      result_df$stat[idx] <- tab$t
      result_df$p[idx] <- tab$P.Value
    }

    if (selected_method == "limma-voom") {
      voom_data <- limma::voom(dge_test, design = design, plot = FALSE)
      fit <- limma::lmFit(voom_data, design)
      fit <- limma::eBayes(fit)
      tab <- limma::topTable(
        fit, coef = coefficient, number = Inf, sort.by = "none"
      )
      idx <- match(rownames(tab), result_df$gene)
      result_df$logFC[idx] <- tab$logFC
      result_df$lfcSE[idx] <-
        fit$stdev.unscaled[, coefficient] * sqrt(fit$s2.post)
      result_df$stat[idx] <- tab$t
      result_df$p[idx] <- tab$P.Value
    }

    if (selected_method %in% c("DESeq2-LRT", "DESeq2-Wald")) {
      integer_counts <- round(count_matrix)
      storage.mode(integer_counts) <- "integer"
      dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = integer_counts,
        colData = sample_metadata,
        design = full_formula
      )
      if (selected_method == "DESeq2-LRT") {
        dds <- DESeq2::DESeq(
          dds,
          test = "LRT",
          reduced = reduced_formula,
          fitType = "parametric",
          sfType = "poscounts",
          betaPrior = FALSE,
          quiet = TRUE
        )
      } else {
        dds <- DESeq2::DESeq(
          dds,
          test = "Wald",
          fitType = "parametric",
          sfType = "poscounts",
          betaPrior = FALSE,
          quiet = TRUE
        )
      }
      res <- DESeq2::results(
        dds,
        contrast = c("group_id", disease_group, control_group),
        independentFiltering = FALSE
      )
      tab <- as.data.frame(res)
      idx <- match(rownames(tab), result_df$gene)
      result_df$baseMean[idx] <- tab$baseMean
      result_df$logFC[idx] <- tab$log2FoldChange
      result_df$lfcSE[idx] <- tab$lfcSE
      result_df$stat[idx] <- tab$stat
      result_df$p[idx] <- tab$pvalue
    }
    result_df
  }

# Per-cell-type analysis
  for (celltype_i in celltype_levels) {

    cell_names <- rownames(metadata)[
      as.character(metadata[[celltype]]) == celltype_i
    ]
    ct_metadata <- metadata[cell_names, , drop = FALSE]
    ct_counts <- counts[, cell_names, drop = FALSE]
    sample_factor <- factor(as.character(ct_metadata[[sample_id]]))

    aggregation_matrix <- Matrix::sparse.model.matrix(~ 0 + sample_factor)
    pseudobulk_counts <- ct_counts %*% aggregation_matrix
    colnames(pseudobulk_counts) <- levels(sample_factor)

    sample_metadata <- unique(data.frame(
      sample_id = as.character(ct_metadata[[sample_id]]),
      group_id = as.character(ct_metadata[[group]]),
      batch_id = as.character(ct_metadata[[batch]]),
      stringsAsFactors = FALSE
    ))
    rownames(sample_metadata) <- sample_metadata$sample_id
    sample_metadata <- sample_metadata[
      colnames(pseudobulk_counts), , drop = FALSE
    ]
    sample_metadata$group_id <- factor(
      sample_metadata$group_id,
      levels = c(control_group, disease_group)
    )
    sample_metadata$batch_id <- factor(sample_metadata$batch_id)

    group_sample_number <- table(sample_metadata$group_id)
    if (any(group_sample_number < 2)) {
      warning(
        "Cell type '", celltype_i,
        "' was skipped because one group had fewer than two samples.",
        call. = FALSE
      )
      next
    }

    pseudobulk_counts <- as.matrix(pseudobulk_counts)
    storage.mode(pseudobulk_counts) <- "integer"

    if (nlevels(sample_metadata$batch_id) > 1) {
      confounding_design <- stats::model.matrix(
        ~ batch_id + group_id, data = sample_metadata
      )
      if (qr(confounding_design)$rank < ncol(confounding_design)) {
        stop(
          "Batch and group are confounded in cell type '", celltype_i,
          "'; their effects cannot be separated.",
          call. = FALSE
        )
      }
    }

    result_df <- run_de_method(
      count_matrix = pseudobulk_counts,
      sample_metadata = sample_metadata,
      selected_method = method
    )
    result_df$fdr <- stats::p.adjust(result_df$p, method = p.adust)
    result_df$significant <- ifelse(
      !is.na(result_df$fdr) & result_df$fdr < alpha &
        abs(result_df$logFC) >= logfc,
      "Yes", "No"
    )
    result_df$direction <- notsig_label
    result_df$direction[
      result_df$significant == "Yes" & result_df$logFC > 0
    ] <- up_label
    result_df$direction[
      result_df$significant == "Yes" & result_df$logFC < 0
    ] <- down_label

    result_df <- result_df[, c(
      "gene", "baseMean", "logFC", "lfcSE", "stat", "p", "fdr",
      "significant", "direction"
    )]
    result_df <- result_df[order(result_df$fdr, na.last = TRUE), ]
    rownames(result_df) <- NULL

    file_prefix <- sanitize_filename(celltype_i)
    method_prefix <- gsub("-", "_", method)
    utils::write.csv(
      result_df,
      file = file.path(
        output_dir,
        paste0(file_prefix, "_pseudobulk_", method_prefix, ".csv")
      ),
      row.names = FALSE
    )

    volcano_df <- result_df
    volcano_df$direction <- factor(
      volcano_df$direction, levels = direction_levels
    )
    volcano_df$minus_log10_fdr <- -log10(
      pmax(volcano_df$fdr, .Machine$double.xmin)
    )
    volcano_plot <- ggplot2::ggplot(
      volcano_df,
      ggplot2::aes(x = logFC, y = minus_log10_fdr, color = direction)
    ) +
      ggplot2::geom_point(size = pt.size, alpha = 0.8, na.rm = TRUE) +
      ggplot2::geom_vline(
        xintercept = c(-logfc, logfc),
        linetype = "dashed", color = "black", linewidth = 0.5
      ) +
      ggplot2::geom_hline(
        yintercept = -log10(alpha),
        linetype = "dashed", color = "black", linewidth = 0.5
      ) +
      ggplot2::scale_color_manual(values = volcano_colors, drop = FALSE) +
      ggplot2::labs(
        title = celltype_i,
        x = paste0("log2FC (", disease_group, " vs ", control_group, ")"),
        y = expression(-log[10](FDR)),
        color = NULL
      ) +
      ggplot2::theme_classic(base_size = 14) +
      ggplot2::theme(
        legend.position = "right",
        plot.title = ggplot2::element_text(hjust = 0.5)
      )

    if (top_n_label > 0) {
      label_df <- volcano_df[
        volcano_df$significant == "Yes" &
          !is.na(volcano_df$p) &
          !is.na(volcano_df$logFC) &
          !is.na(volcano_df$minus_log10_fdr),
        ,
        drop = FALSE
      ]

      label_df <- label_df[order(label_df$p), , drop = FALSE]
      label_df <- utils::head(label_df, n = top_n_label)

      if (nrow(label_df) > 0) {
        volcano_plot <- volcano_plot +
          ggrepel::geom_text_repel(
            data = label_df,
            mapping = ggplot2::aes(
              x = logFC,
              y = minus_log10_fdr,
              label = gene
            ),
            inherit.aes = FALSE,
            color = "black",
            size = 3.2,
            box.padding = 0.4,
            point.padding = 0.2,
            min.segment.length = 0,
            max.overlaps = Inf,
            seed = 123,
            show.legend = FALSE
          )
      }
    }

    ggplot2::ggsave(
      filename = file.path(output_dir, paste0(file_prefix, "_volcano.pdf")),
      plot = volcano_plot,
      width = 6,
      height = 5,
      units = "in"
    )

    all_results[[celltype_i]] <- result_df
    deg_summary[[celltype_i]] <- data.frame(
      celltype = celltype_i,
      direction = factor(
        c(down_label, up_label), levels = c(down_label, up_label)
      ),
      n_DEG = c(
        sum(result_df$direction == down_label, na.rm = TRUE),
        sum(result_df$direction == up_label, na.rm = TRUE)
      ),
      stringsAsFactors = FALSE
    )
  }

  if (length(all_results) == 0) {
    stop("No cell type could be analyzed.", call. = FALSE)
  }

  deg_summary_df <- dplyr::bind_rows(deg_summary)
  deg_summary_df$celltype <- factor(
    deg_summary_df$celltype, levels = names(all_results)
  )
  deg_summary_df$direction <- factor(
    deg_summary_df$direction, levels = c(down_label, up_label)
  )
  bar_colors <- stats::setNames(
    c(cols[1], cols[3]), c(down_label, up_label)
  )
  deg_barplot <- ggplot2::ggplot(
    deg_summary_df,
    ggplot2::aes(x = celltype, y = n_DEG, fill = direction)
  ) +
    ggplot2::geom_col(
      position = ggplot2::position_dodge(width = 0.8), width = 0.7
    ) +
    ggplot2::scale_fill_manual(values = bar_colors, drop = FALSE) +
    ggplot2::labs(
      x = "Cell type", y = "Number of DEGs", fill = NULL
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "right"
    )
  ggplot2::ggsave(
    filename = file.path(output_dir, "DEG_number_by_celltype.pdf"),
    plot = deg_barplot,
    width = 8,
    height = 5,
    units = "in"
  )
  utils::write.csv(
    deg_summary_df,
    file = file.path(output_dir, "DEG_number_by_celltype.csv"),
    row.names = FALSE
  )

  invisible(list(
    DEG_results = all_results,
    DEG_summary = deg_summary_df,
    DEG_barplot = deg_barplot,
    output_dir = output_dir
  ))
}

# Load annotated data
seu = qread("7_一次注释完.qs")
seu$p = 1

# Baseline versus month 6
result <- pseudobulk_de(
  seurat.object = seu,
  group = "Month",
  group_name = c("0", "6"),
  celltype = "celltype1",
  logfc = 1,
  p.adust = "BH",
  dir = "4_6month_celltype1",
  cols = c("blue", "grey50", "red"),
  pt.size = 1,
  sample_id = "orig.ident",
  assay = "RNA",
  method = "edgeR-LRT",
  batch = "p",
  protein_coding_only = T,
  exclude_prefixes = T
)

result <- pseudobulk_de(
  seurat.object = seu,
  group = "Month",
  group_name = c("0", "6"),
  celltype = "celltype2",
  logfc = 1,
  p.adust = "BH",
  dir = "4_6month_celltype2",
  cols = c("blue", "grey50", "red"),
  pt.size = 1,
  sample_id = "orig.ident",
  assay = "RNA",
  method = "edgeR-LRT",
  batch = "p",
  protein_coding_only = T,
  exclude_prefixes = T
)

result <- pseudobulk_de(
  seurat.object = seu,
  group = "Month",
  group_name = c("0", "3"),
  celltype = "celltype1",
  logfc = 1,
  p.adust = "BH",
  dir = "4_3month_celltype1",
  cols = c("blue", "grey50", "red"),
  pt.size = 1,
  sample_id = "orig.ident",
  assay = "RNA",
  method = "edgeR-LRT",
  batch = "p",
  protein_coding_only = T,
  exclude_prefixes = T
)

result <- pseudobulk_de(
  seurat.object = seu,
  group = "Month",
  group_name = c("0", "3"),
  celltype = "celltype2",
  logfc = 1,
  p.adust = "BH",
  dir = "4_3month_celltype2",
  cols = c("blue", "grey50", "red"),
  pt.size = 1,
  sample_id = "orig.ident",
  assay = "RNA",
  method = "edgeR-LRT",
  batch = "p",
  protein_coding_only = T,
  exclude_prefixes = T
)
