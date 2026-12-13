# Longitudinal cell-proportion analysis of the scRNA cohort.
library(Seurat)
library(qs)
library(tidyverse)
library(ggpubr)

cols <- c("#E6194B", "#3CB44B", "#FFE119", "#0082C8", "#F58231",
          "#911EB4", "#46F0F0", "#F032E6", "#D2F53C", "#FABEBE",
          "#008080", "#E6BEFF", "#AA6E28", "#800000", "#AAFFC3",
          "#808000", "#FFD8B1", "#000080", "#808080",
          "#000000", "#1CE6FF", "#FF34FF", "#FF4A46", "#008941",
          "#006FA6", "#A30059", "#FFDBE5", "#7A4900", "#0000A6")

# Analysis configuration
LECANEMAB_P_ADJUST <- "none"

seu = qread("7_一次注释完.qs")
head(seu@meta.data)

DimPlot(seu, split.by = "Month", raster = T,cols = cols,
        group.by = "celltype2")+
  theme_void(base_size = 14)+
  NoAxes()+
  NoLegend()+
  ggtitle(NULL)
ggsave("1_不同月份的umap.pdf", width = 4, height = 2)

# Exact paired Wilcoxon signed-rank test
paired_wilcoxon <- function(difference, min_pairs) {
  nonzero <- difference[difference != 0]
  if (length(difference) < min_pairs) {
    return(list(p = NA_real_, method = "insufficient_pairs"))
  }
  if (!length(nonzero)) {
    return(list(p = 1, method = "all_differences_zero"))
  }
  if (length(nonzero) < 50L) {

    ranks <- as.integer(2 * rank(abs(nonzero), ties.method = "average"))
    positive_sum <- sum(ranks[nonzero > 0])
    total_sum <- sum(ranks)
    distribution <- 1
    for (r in ranks) {
      distribution <- c(distribution, numeric(r)) + c(numeric(r), distribution)
    }
    sums <- seq.int(0L, total_sum)
    extreme <- abs(2 * sums - total_sum) >= abs(2 * positive_sum - total_sum)
    return(list(p = sum(distribution[extreme]) / sum(distribution),
                method = "exact_signed_rank"))
  }
  test <- stats::wilcox.test(nonzero, mu = 0, exact = FALSE, correct = TRUE)
  list(p = test$p.value, method = "normal_approximation")
}

# Longitudinal composition analysis
analyze_lecanemab <- function(seu, out_dir = "lecanemab_cell_proportions",
                              fdr_cutoff = 0.05, min_pairs = 2L,
                              p_adjust_method = LECANEMAB_P_ADJUST) {
  p_adjust_method <- match.arg(p_adjust_method, c("BH", "none"))
  packages <- c("dplyr", "tidyr", "ggplot2", "scales")
  missing_packages <- packages[!vapply(packages, requireNamespace, logical(1),
                                       quietly = TRUE)]
  if (length(missing_packages)) {
    stop("Install required R packages: ", paste(missing_packages, collapse = ", "),
         call. = FALSE)
  }
  stopifnot(length(fdr_cutoff) == 1L, is.finite(fdr_cutoff),
            fdr_cutoff > 0, fdr_cutoff <= 1,
            length(min_pairs) == 1L, is.finite(min_pairs),
            min_pairs >= 2, min_pairs == floor(min_pairs))

  cols <- c("#E6194B", "#3CB44B", "#FFE119", "#0082C8", "#F58231",
            "#911EB4", "#46F0F0", "#F032E6", "#D2F53C", "#FABEBE",
            "#008080", "#E6BEFF", "#AA6E28", "#800000", "#AAFFC3",
            "#808000", "#FFD8B1", "#000080", "#808080", "#FFFFFF",
            "#000000", "#1CE6FF", "#FF34FF", "#FF4A46", "#008941",
            "#006FA6", "#A30059", "#FFDBE5", "#7A4900", "#0000A6")
  months <- c("0", "3", "6")
  month_cols <- setNames(cols[seq_along(months)], months)
  month_offsets <- c("0" = -0.24, "3" = 0, "6" = 0.24)
  comparisons <- list(c("0", "3"), c("3", "6"), c("0", "6"))
  annotation_levels <- c("celltype1", "celltype2")
  unannotated <- "(Unannotated)"

  metadata <- if (is.data.frame(seu)) seu else seu[[]]
  required <- c("orig.ident", "Patient", "Month", annotation_levels)
  missing_cols <- setdiff(required, names(metadata))
  if (length(missing_cols)) {
    stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "),
         call. = FALSE)
  }
  meta <- dplyr::as_tibble(metadata[, required, drop = FALSE])
  meta <- dplyr::mutate(meta, dplyr::across(dplyr::everything(),
                                            ~ trimws(as.character(.x))))

  invalid_id <- is.na(meta$orig.ident) | meta$orig.ident == "" |
    is.na(meta$Patient) | meta$Patient == ""
  if (any(invalid_id)) {
    stop(sum(invalid_id), " cells have a missing orig.ident or Patient.",
         call. = FALSE)
  }
  visit_month <- suppressWarnings(as.numeric(meta$Month))
  keep <- visit_month %in% as.numeric(months)
  if (any(!keep)) {
  }
  meta <- meta[keep, , drop = FALSE]
  if (!nrow(meta)) stop("No cells at months 0, 3, or 6.", call. = FALSE)
  meta$Month <- factor(as.character(visit_month[keep]), levels = months)

  samples <- dplyr::count(meta, orig.ident, Patient, Month, name = "sample_total")
  if (anyDuplicated(samples$orig.ident)) {
    stop("Each orig.ident must map to exactly one Patient and Month.",
         call. = FALSE)
  }
  samples <- dplyr::arrange(samples, Patient, Month, orig.ident)
  samples$sample_order <- seq_len(nrow(samples))
  visits <- dplyr::summarise(dplyr::group_by(samples, Patient, Month),
                             visit_total = sum(sample_total),
                             n_samples = dplyr::n(), .groups = "drop")
  if (any(visits$n_samples > 1L)) {
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_csv <- function(data, filename) {
    utils::write.csv(data, file.path(out_dir, filename), row.names = FALSE,
                     na = "", fileEncoding = "UTF-8")
  }
  save_plot <- function(plot, stem, width, height) {
    ggplot2::ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot,
                    width = width, height = height, limitsize = FALSE, bg = "white")
    ggplot2::ggsave(file.path(out_dir, paste0(stem, ".png")), plot,
                    width = width, height = height, limitsize = FALSE,
                    dpi = 240, bg = "white")
  }

  results <- setNames(vector("list", length(annotation_levels)), annotation_levels)
  for (annotation in annotation_levels) {
    observed_labels <- meta[[annotation]]
    labels <- sort(unique(observed_labels[!is.na(observed_labels) & observed_labels != ""]))
    absent_label <- is.na(observed_labels) | observed_labels == ""
    if (any(absent_label)) {
      observed_labels[absent_label] <- unannotated
      labels <- c(setdiff(labels, unannotated), unannotated)
    }
    extra_colors <- max(0L, length(labels) - length(cols))
    cell_colors <- setNames(
      c(cols, grDevices::hcl.colors(extra_colors, palette = "Dark 3"))[seq_along(labels)],
      labels
    )
    observed <- dplyr::transmute(meta, orig.ident, CellType = observed_labels)
    counts <- dplyr::count(observed, orig.ident, CellType, name = "cell_count")
    bar_data <- tidyr::expand_grid(orig.ident = samples$orig.ident, CellType = labels)
    bar_data <- dplyr::left_join(bar_data, counts, by = c("orig.ident", "CellType"))
    bar_data <- dplyr::left_join(bar_data, samples, by = "orig.ident")
    bar_data <- dplyr::mutate(
      bar_data,
      CellType = factor(CellType, levels = labels),
      cell_count = tidyr::replace_na(cell_count, 0L),
      percent = 100 * cell_count / sample_total
    )
    bar_data <- dplyr::select(bar_data, orig.ident, Patient, Month, sample_order,
                              CellType, cell_count, sample_total, percent)

    box_data <- dplyr::summarise(
      dplyr::group_by(bar_data, Patient, Month, CellType),
      cell_count = sum(cell_count), .groups = "drop"
    )
    box_data <- dplyr::left_join(box_data, visits, by = c("Patient", "Month"))
    box_data <- dplyr::mutate(
      box_data, percent = 100 * cell_count / visit_total,
      celltype_order = as.integer(CellType),
      x = celltype_order + unname(month_offsets[as.character(Month)])
    )
    box_data <- dplyr::arrange(box_data, CellType, Patient, Month)
    box_data <- dplyr::select(box_data, Patient, Month, CellType, celltype_order, x,
                              cell_count, visit_total, n_samples, percent)

    stats_rows <- lapply(labels, function(cell_label) {
      cell_data <- dplyr::filter(box_data, CellType == cell_label)
      wide <- tidyr::pivot_wider(
        dplyr::select(cell_data, Patient, Month, percent),
        names_from = Month, values_from = percent, names_expand = TRUE
      )
      dplyr::bind_rows(lapply(comparisons, function(month_pair) {
        earlier <- wide[[month_pair[1L]]]
        later <- wide[[month_pair[2L]]]
        complete <- stats::complete.cases(earlier, later)
        earlier <- earlier[complete]
        later <- later[complete]
        difference <- round(later - earlier, 12)
        test <- if (cell_label == unannotated) {
          list(p = NA_real_, method = "unannotated")
        } else {
          paired_wilcoxon(difference, min_pairs)
        }
        dplyr::tibble(
          CellType = cell_label, month_earlier = month_pair[1L],
          month_later = month_pair[2L], n_pairs = length(difference),
          n_nonzero_pairs = sum(difference != 0),
          median_pct_earlier = stats::median(earlier),
          median_pct_later = stats::median(later),
          median_change_pp = stats::median(difference),
          p_raw = test$p, test_method = test$method
        )
      }))
    })
    stats_data <- dplyr::bind_rows(stats_rows)
    stats_data$p_adjust_method <- p_adjust_method
    stats_data$p_fdr <- NA_real_
    if (p_adjust_method == "BH") {

      tested <- !is.na(stats_data$p_raw)
      stats_data$p_fdr[tested] <- stats::p.adjust(stats_data$p_raw[tested], method = "BH")
      stats_data$p_for_plot <- stats_data$p_fdr
      label_prefix <- "FDR = "
      stats_suffix <- "_paired_wilcoxon_fdr.csv"
    } else {
      stats_data$p_for_plot <- stats_data$p_raw
      label_prefix <- "p = "
      stats_suffix <- "_paired_wilcoxon_raw.csv"
    }

    stats_data$significant <- !is.na(stats_data$p_for_plot) &
      stats_data$p_for_plot < fdr_cutoff

    annotation_step <- max(1.5, 0.07 * max(box_data$percent))
    tip <- annotation_step * 0.18
    cell_maxima <- dplyr::summarise(dplyr::group_by(box_data, CellType),
                                    cell_max = max(percent), .groups = "drop")
    cell_maxima$CellType <- as.character(cell_maxima$CellType)
    annotations <- dplyr::left_join(dplyr::filter(stats_data, significant),
                                    cell_maxima, by = "CellType")
    annotations <- dplyr::mutate(
      dplyr::group_by(annotations, CellType),
      xmin = match(CellType, labels) + unname(month_offsets[month_earlier]),
      xmax = match(CellType, labels) + unname(month_offsets[month_later]),
      y = cell_max + annotation_step * dplyr::row_number(),
      y_tip = y - tip,
      label_y = y + tip,
      label = paste0(label_prefix,
                     trimws(format.pval(p_for_plot, digits = 2, eps = 1e-99)))
    )
    annotations <- dplyr::ungroup(annotations)

    box_data$show_pair_line <- ave(rep(1L, nrow(box_data)),
                                   box_data$Patient, box_data$CellType,
                                   FUN = length) >= 2L
    write_csv(bar_data, paste0(annotation, "_stacked_bar_data.csv"))
    write_csv(box_data, paste0(annotation, "_boxplot_data.csv"))
    write_csv(stats_data, paste0(annotation, stats_suffix))
    write_csv(annotations, paste0(annotation, "_boxplot_annotations.csv"))

    separator_x <- which(head(samples$Patient, -1L) != tail(samples$Patient, -1L)) + 0.5
    bar_plot <- ggplot2::ggplot(
      bar_data, ggplot2::aes(x = sample_order, y = percent, fill = CellType)
    ) +
      ggplot2::geom_col(data = dplyr::filter(bar_data, cell_count > 0L),
                        width = 0.84, colour = "grey50", linewidth = 0.15) +
      ggplot2::geom_vline(xintercept = separator_x, colour = "grey75", linewidth = 0.3) +
      ggplot2::scale_fill_manual(values = cell_colors, breaks = labels, drop = FALSE) +
      ggplot2::scale_x_continuous(breaks = samples$sample_order, labels = samples$orig.ident,
                                  expand = ggplot2::expansion(add = 0.55)) +
      ggplot2::scale_y_continuous(labels = scales::label_number(suffix = "%"),
                                  expand = ggplot2::expansion(mult = c(0, 0.025))) +
      ggplot2::labs(x = "orig.ident", y = "Percentage of all cells", fill = annotation) +
      ggplot2::theme_classic(base_size = 14) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))

    box_plot <- ggplot2::ggplot(box_data, ggplot2::aes(x = x, y = percent)) +
      ggplot2::geom_boxplot(
        ggplot2::aes(fill = Month, group = interaction(CellType, Month)),
        width = 0.21, outlier.shape = NA, alpha = 0.55, linewidth = 0.4
      ) +
      ggplot2::geom_line(
        data = dplyr::filter(box_data, show_pair_line),
        ggplot2::aes(group = interaction(Patient, CellType)),
        colour = "grey35", alpha = 0.38, linewidth = 0.35
      ) +
      ggplot2::geom_point(ggplot2::aes(colour = Month), size = 1.45, alpha = 0.8) +
      ggplot2::scale_fill_manual(values = month_cols, breaks = months, drop = FALSE) +
      ggplot2::scale_colour_manual(values = month_cols, breaks = months, drop = FALSE,
                                   guide = "none") +
      ggplot2::scale_x_continuous(breaks = seq_along(labels), labels = labels,
                                  expand = ggplot2::expansion(add = 0.50)) +
      ggplot2::scale_y_continuous(labels = scales::label_number(suffix = "%"),
                                  expand = ggplot2::expansion(mult = c(0.025, 0.09))) +
      ggplot2::labs(x = annotation, y = "Percentage of all cells", fill = "Month") +
      ggplot2::theme_classic(base_size = 14) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     legend.position = "top")

    if (nrow(annotations)) {
      box_plot <- box_plot +
        ggplot2::geom_segment(data = annotations, inherit.aes = FALSE,
                              ggplot2::aes(x = xmin, xend = xmax, y = y, yend = y),
                              linewidth = 0.35) +
        ggplot2::geom_segment(data = annotations, inherit.aes = FALSE,
                              ggplot2::aes(x = xmin, xend = xmin, y = y, yend = y_tip),
                              linewidth = 0.35) +
        ggplot2::geom_segment(data = annotations, inherit.aes = FALSE,
                              ggplot2::aes(x = xmax, xend = xmax, y = y, yend = y_tip),
                              linewidth = 0.35) +
        ggplot2::geom_text(data = annotations, inherit.aes = FALSE,
                           ggplot2::aes(x = (xmin + xmax) / 2, y = label_y, label = label),
                           size = 3.2, vjust = 0)
    }

    save_plot(bar_plot, paste0(annotation, "_stacked_bar"),
              max(5, min(45, 4 + 0.28 * nrow(samples))), 5.5)
    save_plot(box_plot, paste0(annotation, "_paired_boxplot"),
              max(5, 2 + 0.5 * length(labels)), 6)
    results[[annotation]] <- list(bar_data = bar_data, box_data = box_data,
                                  stats = stats_data, annotations = annotations,
                                  bar_plot = bar_plot, box_plot = box_plot)
  }
  invisible(results)
}

if (sys.nframe() == 0L && !interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || length(args) > 3L) {
    stop("Usage: Rscript 06_cell_proportion_analysis_scrna_cohort.R seu.rds [out_dir] [BH|none]",
         call. = FALSE)
  }
  result <- analyze_lecanemab(
    readRDS(args[1L]),
    out_dir = if (length(args) >= 2L) args[2L] else "lecanemab_cell_proportions",
    p_adjust_method = if (length(args) == 3L) args[3L] else LECANEMAB_P_ADJUST
  )
} else if (exists("seu", inherits = TRUE)) {
  result <- analyze_lecanemab(get("seu", inherits = TRUE))
}

# Cytotoxic marker expression
VlnPlot(seu, features = c("PRF1", "GZMB", "GZMK", "TNF","IFNG"),
        group.by = "celltype2",
        split.by = "Month",
        pt.size = 0,
        cols = cols,
        ncol = 2)&
  geom_boxplot(outliers = FALSE)&
  stat_compare_means(label = "p.signif") &
  xlab(NULL)
ggsave("1_杀伤标记物vlnplot.pdf", width = 8, height = 12)

library(scales)

# Group-level composition
df <- seu@meta.data %>%
  filter(!is.na(Month), !is.na(celltype2)) %>%
  mutate(Month = factor(Month, levels = c("0", "3", "6"))) %>%
  filter(!is.na(Month)) %>%
  count(Month, celltype2, name = "Count") %>%
  group_by(Month) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

ggplot(df, aes(x = Month, y = Proportion, fill = celltype2)) +
  geom_col(
    width = 0.7,
    color = "white",
    linewidth = 0.2
  ) +
  scale_fill_manual(values = cols) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.2),
    expand = c(0, 0)
  ) +
  labs(
    x = "Month",
    y = "Cell proportion",
    fill = "Cell type"
  ) +
  theme_classic(base_size = 14)+
  ggtitle("Longitudinal changes in immune cell composition")
ggsave("4_堆砌柱状图.pdf", width = 6, height = 4)
