# AUCell-based LRARG response-score calculation.
library(Seurat)
library(tidyverse)
library(ggpubr)
library(qs)
library(AUCell)
library(SingleCellExperiment)
library(openxlsx)

seu = qread("7_一次注释完.qs")

cols <- c("#E6194B", "#3CB44B", "#FFE119", "#0082C8", "#F58231",
          "#911EB4", "#46F0F0", "#F032E6", "#D2F53C", "#FABEBE",
          "#008080", "#E6BEFF", "#AA6E28", "#800000", "#AAFFC3",
          "#808000", "#FFD8B1", "#000080", "#808080",
          "#000000", "#1CE6FF", "#FF34FF", "#FF4A46", "#008941",
          "#006FA6", "#A30059", "#FFDBE5", "#7A4900", "#0000A6")

# Gene set
degs <- read.table("Lec_MR_intersection.txt")[, 1]
degs <- unique(as.character(degs))

# Expression matrix
exprMatrix <- GetAssayData(
  object = seu,
  assay = "RNA",
  layer = "counts"
)

degs_use <- intersect(degs, rownames(exprMatrix))

geneSets <- list(
  Lecanemab_response_score = degs_use
)

set.seed(123)

# AUCell scoring
cells_rankings <- AUCell_buildRankings(
  exprMatrix,
  plotStats = FALSE
)

cells_AUC <- AUCell_calcAUC(
  geneSets,
  cells_rankings,
  aucMaxRank = ceiling(0.05 * nrow(exprMatrix)),
  normAUC = TRUE
)

auc_matrix <- getAUC(cells_AUC)

LRS <- auc_matrix["Lecanemab_response_score", ]

# Attach scores to metadata
seu$LRS <- LRS[colnames(seu)]

seu$Lecanemab_response_score <- seu$LRS

head(seu@meta.data)
summary(seu$LRS)

# Visualisation
VlnPlot(seu, features = "LRS", group.by = "celltype1", pt.size = 0, sort = T, cols = cols)+
  geom_boxplot(outliers = F, width = .1)+
  stat_compare_means(label.x = 1.5, label.y = 0.2)+
  theme_classic(base_size = 14)+
  NoLegend()+
  RotatedAxis()+
  xlab(NULL)+
  ylab("LRS Score")
ggsave("LRS_Score.pdf", width = 5, height = 4)

VlnPlot(seu, features = "LRS", group.by = "celltype2", pt.size = 0, sort = T, cols = cols)+
  geom_boxplot(outliers = F, width = .1)+
  stat_compare_means(label.x = 2, label.y = 0.2)+
  theme_classic(base_size = 14)+
  NoLegend()+
  RotatedAxis()+
  xlab(NULL)+
  ylab("LRS Score")
ggsave("LRS_Score2.pdf", width = 8, height = 4)

seu@active.ident = seu$celltype1 %>% as.factor()
FeaturePlot(
  object = seu,
  features = "LRS",
  reduction = "umap",
  max.cutoff = 1.5,
  label = T,
  cols = c(
    "#FFEFD5",
    "#E6E6FA",
    "#87CEFA",
    "#6495ED",
    "#4169E1",
    "#0000CD",
    "#000080"
  )
) +
  scale_x_continuous("") +
  scale_y_continuous("") +
  theme_void(base_size = 14) +
  ggtitle("LRS")

ggsave("featureplot_lrs.pdf", width = 4.5, height = 4)
