# Cell-fraction estimation with quanTIseq.
df = readRDS("transcriptome_tpm.rds")
head(df)

suppressPackageStartupMessages({
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }

  cran_pkgs <- c(
    "dplyr", "tidyr", "stringr", "ggplot2", "ggpubr",
    "purrr", "tibble", "ggsci"
  )
  for (pkg in cran_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg)
    }
  }

  if (!requireNamespace("quantiseqr", quietly = TRUE)) {
    BiocManager::install("quantiseqr", ask = FALSE, update = FALSE)
  }

  library(quantiseqr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggpubr)
  library(purrr)
  library(tibble)
  library(ggsci)
})

# Input matrix preparation
expr <- as.matrix(df)
storage.mode(expr) <- "numeric"

if (is.null(rownames(expr)) || any(rownames(expr) == "" | is.na(rownames(expr)))) {
  stop("Row names of df must be HGNC gene symbols.")
}
if (is.null(colnames(expr)) || any(colnames(expr) == "" | is.na(colnames(expr)))) {
  stop("Column names of df must be sample names.")
}
if (any(expr < 0, na.rm = TRUE)) {
  stop("The TPM matrix must not contain negative values.")
}

expr <- expr[rowSums(is.na(expr)) < ncol(expr), , drop = FALSE]
expr[is.na(expr)] <- 0

collapse_dup_by_median <- function(mat) {
  if (!anyDuplicated(rownames(mat))) return(mat)

  tmp <- data.frame(Gene = rownames(mat), mat, check.names = FALSE)
  tmp <- tmp %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      dplyr::across(dplyr::everything(), ~ stats::median(.x, na.rm = TRUE)),
      .groups = "drop"
    )

  out <- as.matrix(tmp[, -1, drop = FALSE])
  rownames(out) <- tmp$Gene
  storage.mode(out) <- "numeric"
  out
}
expr <- collapse_dup_by_median(expr)

# Sample metadata parsing
sample_info <- data.frame(Sample = colnames(expr), stringsAsFactors = FALSE) %>%
  tidyr::separate(
    col = Sample,
    into = c("Group_raw", "PatientID", "Time_raw"),
    sep = "_",
    remove = FALSE
  ) %>%
  dplyr::mutate(
    Group = dplyr::case_when(
      stringr::str_to_lower(Group_raw) %in% c("control", "ctrl", "con") ~ "Control",
      stringr::str_to_lower(Group_raw) %in% c("lec", "lecanemab", "leca") ~ "Lec",
      TRUE ~ Group_raw
    ),
    Time = dplyr::case_when(
      Time_raw %in% c("0") ~ "V0",
      Time_raw %in% c("3", "6", "9", "12") ~ "V1",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::select(Sample, PatientID, Group, Time)

if (any(is.na(sample_info$PatientID)) || any(sample_info$PatientID == "")) {
  stop("Sample-name parsing failed: PatientID must be non-empty (e.g. Lec_15_0, Con_8_1)")
}
if (any(is.na(sample_info$Time))) {
  stop("Sample-name parsing failed: Time must be 0/3/6/9/12 (e.g. Lec_15_0, Con_8_12)")
}

sample_info <- sample_info %>%
  dplyr::filter(Time %in% c("V0", "V1"))

expr <- expr[, sample_info$Sample, drop = FALSE]

saveRDS(expr, "transcriptome_tpm_standardized.rds")

# quanTIseq deconvolution
ti <- quantiseqr::run_quantiseq(
  expression_data = expr,
  signature_matrix = "TIL10",
  is_arraydata = FALSE,
  is_tumordata = FALSE,
  scale_mRNA = TRUE
)

ti_df <- as.data.frame(ti, check.names = FALSE)
ti_df$Sample <- rownames(ti_df)

ti_long <- ti_df %>%
  tibble::as_tibble() %>%
  tidyr::pivot_longer(
    cols = -Sample,
    names_to = "CellType",
    values_to = "Fraction"
  ) %>%
  dplyr::mutate(
    CellType = gsub("^quanTIseq_TIL10_", "", CellType)
  ) %>%
  dplyr::left_join(sample_info, by = "Sample")

celltype_order <- c(
  "B.cells",
  "Macrophages.M1",
  "Macrophages.M2",
  "Monocytes",
  "Neutrophils",
  "NK.cells",
  "T.cells.CD4",
  "T.cells.CD8",
  "Tregs",
  "Dendritic.cells"
)

ti_long <- ti_long %>%
  dplyr::mutate(
    CellType = factor(CellType, levels = celltype_order)
  )

plot_df <- ti_long %>%
  dplyr::filter(
    Group %in% c("Control", "Lec"),
    Time %in% c("V0", "V1"),
    CellType %in% celltype_order
  ) %>%
  dplyr::group_by(Group, CellType, PatientID) %>%
  dplyr::filter(all(c("V0", "V1") %in% Time)) %>%
  dplyr::ungroup()

pair_n <- plot_df %>%
  dplyr::distinct(Group, PatientID) %>%
  dplyr::count(Group, name = "n_pairs")

# Paired Wilcoxon test
safe_wilcox <- function(dat) {
  dat <- dat %>%
    dplyr::mutate(Time = factor(Time, levels = c("V0", "V1"))) %>%
    dplyr::arrange(PatientID, Time)

  wide_dat <- dat %>%
    dplyr::select(PatientID, Time, Fraction) %>%
    tidyr::pivot_wider(names_from = Time, values_from = Fraction) %>%
    dplyr::filter(!is.na(V0) & !is.na(V1))

  x <- wide_dat$V0
  y <- wide_dat$V1

  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  if (all(x == y)) return(1)

  stats::wilcox.test(x, y, paired = TRUE, exact = FALSE)$p.value
}

stat_res <- plot_df %>%
  dplyr::group_by(Group, CellType) %>%
  dplyr::group_modify(~{
    pv <- tryCatch(
      safe_wilcox(.x),
      error = function(e) NA_real_
    )
    tibble::tibble(
      n_pairs = dplyr::n_distinct(.x$PatientID),
      p = pv
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(Group) %>%
  dplyr::mutate(p.adj = p.adjust(p, method = "none")) %>%
  dplyr::ungroup()

write.csv(ti_df, "quanTIseq_cell_fraction_by_sample.csv", row.names = FALSE)
write.csv(ti_long, "quanTIseq_cell_fraction_long.csv", row.names = FALSE)
write.csv(stat_res, "quanTIseq_paired_wilcox_V0_vs_V1.csv", row.names = FALSE)

# Paired boxplots
cors <- grDevices::adjustcolor(c("#669ABA", "#BE1240"), alpha.f = 0.5)

make_one_plot <- function(dat, grp, celltype) {
  d <- dat %>%
    dplyr::filter(Group == grp, CellType == celltype) %>%
    dplyr::mutate(Time = factor(Time, levels = c("V0", "V1"))) %>%
    dplyr::arrange(PatientID, Time)

  ggpubr::ggboxplot(
    d,
    x = "Time",
    y = "Fraction",
    color = "Time",
    fill = "Time",
    palette = c(cors[1], cors[2]),
    add = "point",
    add.params = list(size = 1.5, alpha = 0.85)
  ) +
    geom_line(
      aes(group = PatientID),
      color = "grey70",
      linewidth = 0.45,
      alpha = 0.8
    ) +
    ggpubr::stat_compare_means(
      comparisons = list(c("V0", "V1")),
      method = "wilcox.test",
      paired = TRUE,
      label = "p.signif",
      hide.ns = FALSE,
      bracket.size = 0.5,
      tip.length = 0.02
    ) +
    labs(
      title = as.character(celltype),
      x = NULL,
      y = "Estimated cell fraction"
    ) +
    ggpubr::theme_pubr(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none"
    )
}

make_group_panel <- function(dat, grp, ncol = 3) {
  cts <- dat %>%
    dplyr::filter(Group == grp) %>%
    dplyr::pull(CellType) %>%
    as.character() %>%
    unique()

  cts <- celltype_order[celltype_order %in% cts]

  plist <- purrr::map(cts, ~ make_one_plot(dat, grp, .x))

  ggpubr::ggarrange(
    plotlist = plist,
    ncol = ncol,
    nrow = ceiling(length(plist) / ncol)
  )
}

p_control <- make_group_panel(plot_df, "Control", ncol = 5)
p_lec     <- make_group_panel(plot_df, "Lec", ncol = 5)

ggplot2::ggsave(
  "quanTIseq_Control_V0_vs_V1_paired_boxplots.pdf",
  p_control, width = 14, height = 8
)
ggplot2::ggsave(
  "quanTIseq_Lec_V0_vs_V1_paired_boxplots.pdf",
  p_lec, width = 14, height = 8
)
ggplot2::ggsave(
  "quanTIseq_Control_V0_vs_V1_paired_boxplots.png",
  p_control, width = 14, height = 8, dpi = 300
)
ggplot2::ggsave(
  "quanTIseq_Lec_V0_vs_V1_paired_boxplots.png",
  p_lec, width = 14, height = 8, dpi = 300
)

# Baseline-referenced log-fold-change plots
frac_wide <- read.csv(
  "quanTIseq_cell_fraction_by_sample.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"Sample" %in% colnames(frac_wide)) {
  stop("Input must contain a Sample column.")
}

fc_long <- frac_wide %>%
  tibble::as_tibble() %>%
  tidyr::pivot_longer(
    cols = -Sample,
    names_to = "CellType",
    values_to = "Fraction"
  ) %>%
  dplyr::mutate(
    CellType = gsub("^quanTIseq_TIL10_", "", CellType)
  )

sample_info_fc <- data.frame(Sample = unique(fc_long$Sample), stringsAsFactors = FALSE) %>%
  tidyr::separate(
    col = Sample,
    into = c("Group_raw", "PatientID", "Month_raw"),
    sep = "_",
    remove = FALSE
  ) %>%
  dplyr::mutate(
    Group = dplyr::case_when(
      stringr::str_to_lower(Group_raw) %in% c("control", "ctrl", "con") ~ "Control",
      stringr::str_to_lower(Group_raw) %in% c("lec", "lecanemab", "leca") ~ "Lec",
      TRUE ~ Group_raw
    ),
    Month = suppressWarnings(as.numeric(Month_raw))
  ) %>%
  dplyr::select(Sample, PatientID, Group, Month)

if (any(is.na(sample_info_fc$Month))) {
  stop("Sample-name parsing failed: third field must be a month (e.g. Lec_15_3, Con_8_12)")
}

fc_long <- fc_long %>%
  dplyr::left_join(sample_info_fc, by = "Sample")

fc_long <- fc_long %>%
  dplyr::filter(
    Group %in% c("Control", "Lec"),
    Month %in% c(0, 3, 6, 9, 12),
    CellType %in% celltype_order
  ) %>%
  dplyr::mutate(
    CellType = factor(CellType, levels = celltype_order)
  )

eps <- 1e-6

fc_plot_df <- fc_long %>%
  dplyr::group_by(Group, PatientID, CellType) %>%
  dplyr::filter(any(Month == 0)) %>%
  dplyr::mutate(
    baseline = Fraction[Month == 0][1],
    logFC = log2(Fraction + eps) - log2(baseline + eps)
  ) %>%
  dplyr::ungroup()

write.csv(fc_plot_df, "quanTIseq_cell_fraction_logFC_long.csv", row.names = FALSE)

fc_all <- fc_plot_df %>%
  dplyr::filter(Month %in% c(0, 3, 6, 9, 12))

fc_sum <- fc_all %>%
  dplyr::group_by(Group, CellType, Month) %>%
  dplyr::summarise(
    n = sum(is.finite(logFC)),
    mean_logFC = mean(logFC, na.rm = TRUE),
    sd_logFC = stats::sd(logFC, na.rm = TRUE),
    sem_logFC = sd_logFC / sqrt(n),
    median_logFC = stats::median(logFC, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(fc_sum, "quanTIseq_cell_fraction_logFC_summary.csv", row.names = FALSE)

safe_wilcox_paired_vec <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  if (all(x == y)) return(1)
  stats::wilcox.test(x, y, paired = TRUE, exact = FALSE)$p.value
}

safe_wilcox_unpaired <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  if (all(x == x[1]) && all(y == y[1]) && x[1] == y[1]) return(1)
  stats::wilcox.test(x, y, paired = FALSE, exact = FALSE)$p.value
}

stat_lec_vs_base <- purrr::map_dfr(c(3, 6, 9, 12), function(mo) {
  fc_all %>%
    dplyr::filter(Group == "Lec", Month %in% c(0, mo)) %>%
    dplyr::group_by(CellType, PatientID) %>%
    dplyr::filter(all(c(0, mo) %in% Month)) %>%
    dplyr::ungroup() %>%
    dplyr::select(CellType, PatientID, Month, logFC) %>%
    tidyr::pivot_wider(names_from = Month, values_from = logFC, names_prefix = "M") %>%
    dplyr::group_by(CellType) %>%
    dplyr::summarise(
      n = dplyr::n(),
      p = safe_wilcox_paired_vec(M0, .data[[paste0("M", mo)]]),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Month = mo,
      comparison = paste0("0m_vs_", mo, "m")
    )
}) %>%
  dplyr::group_by(Month) %>%
  dplyr::mutate(p.adj = p.adjust(p, method = "none")) %>%
  dplyr::ungroup()

stat_12m_between <- fc_all %>%
  dplyr::filter(Month == 12, Group %in% c("Lec", "Control")) %>%
  dplyr::group_by(CellType) %>%
  dplyr::summarise(
    n_lec = sum(Group == "Lec"),
    n_con = sum(Group == "Control"),
    p = safe_wilcox_unpaired(
      logFC[Group == "Lec"],
      logFC[Group == "Control"]
    ),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    p.adj = p.adjust(p, method = "none"),
    Month = 12,
    comparison = "Lec_vs_Control_at_12m"
  )

write.csv(stat_lec_vs_base, "quanTIseq_Lec_followup_vs_baseline_logFC_wilcox.csv", row.names = FALSE)
write.csv(stat_12m_between, "quanTIseq_12m_Lec_vs_Control_logFC_wilcox.csv", row.names = FALSE)

p_to_signif <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "NA",
    p <= 0.05   ~ "*",
    TRUE ~ "ns"
  )
}

y_range_df <- fc_all %>%
  dplyr::group_by(CellType) %>%
  dplyr::summarise(
    ymin = min(logFC, na.rm = TRUE),
    ymax = max(logFC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    ymin = ifelse(is.finite(ymin), ymin, -0.5),
    ymax = ifelse(is.finite(ymax), ymax,  0.5),
    yrng = pmax(ymax - ymin, 0.5)
  )

ann_lec <- stat_lec_vs_base %>%
  dplyr::left_join(y_range_df, by = "CellType") %>%
  dplyr::group_by(CellType) %>%
  dplyr::arrange(Month, .by_group = TRUE) %>%
  dplyr::mutate(
    label = p_to_signif(p.adj),
    y = ymax + yrng * (0.10 + 0.12 * (dplyr::row_number() - 1)),
    x1 = 0,
    x2 = Month,
    xmid = (x1 + x2) / 2
  ) %>%
  dplyr::ungroup()

ann_12m <- stat_12m_between %>%
  dplyr::left_join(y_range_df, by = "CellType") %>%
  dplyr::mutate(
    label = p_to_signif(p.adj),
    y = ymax + yrng * 0.65,
    x1 = 12,
    x2 = 12.25,
    xmid = (x1 + x2) / 2
  )

igv_cols <- ggsci::pal_igv()(10)
group_cols <- c("Lec" = igv_cols[2], "Control" = igv_cols[1])

fc_sum_plot <- fc_sum %>%
  dplyr::mutate(
    Month_plot = dplyr::case_when(
      Group == "Lec" ~ Month,
      Group == "Control" & Month == 12 ~ 12,
      Group == "Control" & Month == 0  ~ 0,
      TRUE ~ Month
    )
  )

p_fc = ggplot() +

  geom_line(
    data = fc_sum_plot,
    aes(
      x = Month_plot,
      y = median_logFC,
      group = Group,
      color = Group
    ),
    linewidth = 0.8
  ) +

  geom_point(
    data = fc_sum_plot,
    aes(
      x = Month_plot,
      y = median_logFC,
      color = Group
    ),
    size = 2.2
  ) +

  geom_errorbar(
    data = fc_sum_plot,
    aes(
      x = Month_plot,
      ymin = median_logFC - sem_logFC,
      ymax = median_logFC + sem_logFC,
      color = Group
    ),
    width = 0.18,
    linewidth = 0.6
  ) +

  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +

  geom_segment(
    data = ann_lec,
    aes(x = x1, xend = x2, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +

  geom_segment(
    data = ann_lec,
    aes(x = x1, xend = x1, y = y, yend = y - yrng * 0.03),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +

  geom_segment(
    data = ann_lec,
    aes(x = x2, xend = x2, y = y, yend = y - yrng * 0.03),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +

  geom_text(
    data = ann_lec,
    aes(x = xmid, y = y + yrng * 0.03, label = label),
    inherit.aes = FALSE,
    size = 3
  ) +

  geom_segment(
    data = ann_12m,
    aes(x = x1, xend = x2, y = y, yend = y),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +

  geom_segment(
    data = ann_12m,
    aes(x = x1, xend = x1, y = y, yend = y - yrng * 0.03),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +

  geom_segment(
    data = ann_12m,
    aes(x = x2, xend = x2, y = y, yend = y - yrng * 0.03),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +

  geom_text(
    data = ann_12m,
    aes(x = xmid, y = y + yrng * 0.03, label = label),
    inherit.aes = FALSE,
    size = 3
  ) +

  facet_wrap(~ CellType, scales = "free_y", ncol = 5) +
  scale_x_continuous(
    breaks = c(0, 3, 6, 9, 12),
    labels = c("0", "3", "6", "9", "12"),
    limits = c(-0.2, 12.8)
  ) +
  scale_color_manual(values = group_cols) +
  labs(
    x = "Month",
    y = "log2 Fold Change",
    title = "Immune cell fraction logFC over follow-up"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "top"
  )

ggplot2::ggsave(
  "quanTIseq_logFC_timecourse_errorbar_plot.pdf",
  p_fc, width = 16, height = 8.5
)
ggplot2::ggsave(
  "quanTIseq_logFC_timecourse_errorbar_plot.png",
  p_fc, width = 16, height = 8.5, dpi = 300
)

p_fc
