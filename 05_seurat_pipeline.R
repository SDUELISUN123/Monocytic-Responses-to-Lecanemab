# Seurat processing, annotation and sub-clustering pipeline.
library(DoubletFinder)
library(dplyr)
library(ggplot2)

# Quality control, normalisation and doublet removal
process_seurat_object <- function(seu) {

  seu = CreateSeuratObject(seu)

  seu[["percent.mt"]] <- PercentageFeatureSet(object = seu, pattern = "^MT-")

  seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = "^RP[SL]")

  seu[["percent.hb"]] <- PercentageFeatureSet(seu, pattern = "^HB[^(P)]")

  seu2 = subset(seu, percent.mt < 15 & nFeature_RNA > 200 & nFeature_RNA < 5000 &
                  nCount_RNA < 20000)

  seu <- seu %>%
    NormalizeData(normalization.method = "LogNormalize",
                  scale.factor = 10000) %>%
    FindVariableFeatures(nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA() %>%
    FindNeighbors(dims = 1:20) %>%
    FindClusters(resolution = 1) %>%
    RunUMAP(dims = 1:20)

  dim(seu)

  sweep.res <- paramSweep(seu, PCs = 1:10, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  opt.pK <- as.numeric(bcmvn$pK[which.max(bcmvn$BCmetric)])

  nExp_poi <- round(0.075 * ncol(seu))

  annotations <- seu$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))

  seu <- doubletFinder(seu,
                       PCs = 1:10,
                       pN = 0.25,
                       pK = opt.pK,
                       nExp = nExp_poi.adj,
                       sct = FALSE)
  df_col <- tail(grep("^DF.classifications", colnames(seu@meta.data), value = TRUE), 1)
  seu$DF.classifications <- seu@meta.data[[df_col]]

  colnames(seu@meta.data)[ncol(seu@meta.data)]<-"DF.classifications"
  seu <- seu[,seu$DF.classifications%in%'Singlet']

  return(seu)
}

library(tidyverse)
library(anndataR)
library(Seurat)
library(scCustomize)
library(qs)

# Per-sample processing
files = list.files(path = "data")
dir.create("data_processed")

for (i in 1:length(files) {
  seu = Read10X(paste0("data/", files[i]))

  seu = process_seurat_object(seu = seu)

  qsave(seu, paste0("data_processed/", files[i], ".qs"))

  Sys.sleep(1); gc()
}

# Sample merging
files = list.files(path = "data_procressed/")

for (file in files) {
  tmp = qread(paste0("data_procressed/", file))

  if (file == files[1]) {
    tmp2 = tmp
  } else {
    tmp2 = merge(tmp2, tmp)
  }

}

seu = tmp2
rm(tmp2); gc()
qsave(seu, "1_merged_not_joinlayer.qs")
seu = JoinLayers(seu)
qsave(seu, "1_merged.qs")

library(harmony)

# Dimensionality reduction and first annotation
seu = qread("1_merged.qs")

seu<-NormalizeData(seu) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(verbose = T) %>%
  RunPCA(npcs = 50)

ElbowPlot(seu,ndims = 50)
seu <- FindNeighbors(object = seu, dims = 1:20, reduction = "pca")
seu <- FindClusters(object = seu, resolution = 0.5)
seu <- RunUMAP(object = seu, dims = 1:20, reduction = "pca")

DimPlot(seu, group.by = "seurat_clusters", raster = T, label = T)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("3_cluster_UMAP.pdf", width = 5, height = 5)
qsave(seu, "3_umap.qs")

genes <- list(
  Other = c('PTPRC', 'LYZ', 'CST3'),
  T_cells = c('CD3D', 'CD3E', 'CD8A', 'CD4'),
  NK = c('KLRD1', 'NKG7', 'NCAM1'),
  B_cells = c('MS4A1', 'CD79A', 'CD79B', 'CD19'),
  Plasma_cells = c('JCHAIN', 'MZB1', 'IGHG1', 'XBP1', 'IGHM'),
  Monocytes = c('IFITM3', 'FCN1'),
  Classical_monocytes = c('CD14', 'VCAN'),
  Non_Classical_monocytes = c('FCGR3A'),
  Macrophages = c('C1QA', 'MRC1', 'CD163', 'CD68'),
  pDCs = c('IL3RA', 'CLEC4C', 'LILRB4'),
  cDC1 = c('CD1C', 'CD1E', 'FCER1A'),
  cDC2 = c('XCR1', 'CLEC9A', 'IDO1'),
  MatureDCs = c('LAMP3', 'CCR7', 'CCL19'),
  Platelets = c('TUBB1', 'PF4', 'PPBP'),
  Erythrocytes = c('HBB', 'HBA1', 'GYPA', 'ALAS2'),
  Mast_cells = c('TPSAB1', 'TPSB2', 'CPA3', 'KIT'),
  Neutrophils = c('CSF3R', 'CXCR2', 'FCGR3B', 'CAMP', 'LCN2', 'S100A8', 'S100A9'),
  Eosinophils = c('EPX', 'CLC'),
  Basophils = c('GATA2', 'MS4A2')
)

genes_vec <- unique(unlist(genes, use.names = FALSE))
genes_vec <- genes_vec[genes_vec %in% rownames(seu)]

library(paletteer)
DotPlot(seu, features = genes_vec) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  ) +
  scale_color_paletteer_c(
    "ggthemes::Red-Blue-White Diverging",
    direction = -1
  ) +
  ggtitle(paste0("All cells(n=", ncol(seu), ")"))
ggsave("3_cluster_dotplot.pdf", width = 13, height = 9)

seu@active.ident = seu$seurat_clusters
seu = RenameIdents(seu,
                   "0" = "NK_T",
                   "1" = "NK_T",
                   "2" = "NK_T",
                   "3" = "NK_T",
                   "4" = "NK_T",
                   "5" = "Mono_Macro",
                   "6" = "Mono_Macro",
                   "7" = "B_Plasma",
                   "8" = "NK_T",
                   "9" = "NK_T",
                   "10" = "B_Plasma",
                   "11" = "NK_T",
                   "12" = "Neutrophil",
                   "13" = "RBC",
                   "14" = "Mono_Macro",
                   "15" = "PLT",
                   "16" = "NK_T",
                   "17" = "RBC",
                   "18" = "NK_T",
                   "19" = "cDC",
                   "20" = "Mono_Macro",
                   "21" = "Mono_Macro",
                   "22" = "B_Plasma",
                   "23" = "NK_T",
                   "24" = "RBC",
                   "25" = "B_Plasma",
                   "26" = "Mono_Macro",
                   "27" = "pDC",
                   "28" = "RBC",
                   "29" = "B_Plasma",
                   "30" = "RBC"
)
seu$celltype1 = seu@active.ident

DimPlot(seu, group.by = "celltype1", raster = T, label = T)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("3_celltype1_UMAP.pdf", width = 5, height = 5)

qsave(seu, "seu.qs")

library(patchwork)

genes <- list(
  Other = c('PTPRC', 'LYZ', 'CST3'),
  T_cells = c('CD3D', 'CD3E', 'CD8A', 'CD4'),
  NK = c('KLRD1', 'NKG7', 'NCAM1'),
  B_cells = c('MS4A1', 'CD79A', 'CD79B', 'CD19'),
  Plasma_cells = c('JCHAIN', 'MZB1', 'IGHG1', 'XBP1', 'IGHM'),
  Monocytes = c('IFITM3', 'FCN1'),
  Classical_monocytes = c('CD14', 'VCAN'),
  Non_Classical_monocytes = c('FCGR3A'),
  Macrophages = c('C1QA', 'MRC1', 'CD163', 'CD68'),
  pDCs = c('IL3RA', 'CLEC4C', 'LILRB4'),
  cDC1 = c('CD1C', 'CD1E', 'FCER1A'),
  cDC2 = c('XCR1', 'CLEC9A', 'IDO1'),
  MatureDCs = c('LAMP3', 'CCR7', 'CCL19'),
  Platelets = c('TUBB1', 'PF4', 'PPBP'),
  Erythrocytes = c('HBB', 'HBA1', 'GYPA', 'ALAS2'),
  Mast_cells = c('TPSAB1', 'TPSB2', 'CPA3', 'KIT'),
  Neutrophils = c('CSF3R', 'CXCR2', 'FCGR3B', 'CAMP', 'LCN2', 'S100A8', 'S100A9'),
  Eosinophils = c('EPX', 'CLC'),
  Basophils = c('GATA2', 'MS4A2')
)

seu = qread("3_每种细胞分开/RBC.qs")

genes_vec <- unique(unlist(genes, use.names = FALSE))
genes_vec <- genes_vec[genes_vec %in% rownames(seu)]

# Sub-clustering pipeline
pip = function(seu.file){

  seu = qread(seu.file)

  seu<-NormalizeData(seu) %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = 50) %>%
    RunHarmony("Patient") %>%
    FindNeighbors(dims = 1:20, reduction = "harmony") %>%
    FindClusters(resolution = 0.5) %>%
    RunUMAP(dims = 1:20, reduction = "harmony")

  return(seu)
}

seu = pip("5_最终的每种细胞分开/pDC.qs")

DimPlot(seu, group.by = "seurat_clusters", label = T)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("UMAP.pdf", width = 8, height = 3)

DotPlot(seu, genes_vec)+
  RotatedAxis()

seu$celltype2 = "pDC"

dim(seu)
qsave(seu, "pDC_去杂.qs")

rm(seu); gc()

seu = pip("5_最终的每种细胞分开/cDC.qs")

DimPlot(seu, group.by = "seurat_clusters", label = T)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("UMAP.pdf", width = 8, height = 8)

DotPlot(seu, genes_vec)+
  RotatedAxis()

to_del = c(6)
seu = seu[,!seu$seurat_clusters %in% to_del]

seu$celltype2 = ifelse(seu$seurat_clusters == 5, "cDC2", "cDC1")
UMAPPlot(seu, group.by = "celltype2")

dim(seu)
qsave(seu, "cDC_去杂.qs")

rm(seu); gc()

seu = pip("5_最终的每种细胞分开/Neutrophil.qs")

DimPlot(seu, group.by = "seurat_clusters", label = T)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("UMAP.pdf", width = 8, height = 8)

DotPlot(seu, genes_vec)+
  RotatedAxis()

seu$celltype2 = seu$celltype1

dim(seu)
qsave(seu, "Neutrophil_去杂.qs")

rm(seu); gc()

seu = pip("5_最终的每种细胞分开/Mono_Macro.qs")

DimPlot(seu, group.by = "seurat_clusters", label = T)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("UMAP.pdf", width = 8, height = 8)

DotPlot(seu, genes_vec)+
  RotatedAxis()

DotPlot(seu,
        c("CD14", "CCL3",
          "HLA-DPB1",
          "VCAN",
          "FCGR3A",
          "CD68",
          "CD163",
          "IL1B",
          "SPP1",
          "C1QC",
          "CCL3L1",
          "EREG",
          "DNAJB1",
          "WDR74"))+
  RotatedAxis()
seu@active.ident = seu$seurat_clusters
seu$celltype2 = ifelse(seu$seurat_clusters %in% c(3,6,7), "Mono_CD16", "Mono_CD14")

dim(seu)
qsave(seu, "Mono_Macro_去杂.qs")

p1 = FeaturePlot(seu, c("CD68"), raster = F)+
  theme_void(base_size = 14)+
  NoLegend()
p2 = FeaturePlot(seu, c("FCGR3A", "CD14"), blend = TRUE, raster = F)[[3]] +
  theme_void(base_size = 14)+
  NoLegend()
p1|p2
ggsave("5_Mono_Macro_亚群注释featureplot.pdf", width = 8, height = 4)

rm(seu); gc()

seu = pip("5_最终的每种细胞分开/B_Plasma.qs")

DimPlot(seu, group.by = "seurat_clusters", label = T, raster = TRUE)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("UMAP.pdf", width = 8, height = 8)

DotPlot(seu, genes_vec)+
  RotatedAxis()

seu = seu[,!seu$seurat_clusters %in% c(8)]

DotPlot(seu, c(
  "IGHD", "TCL1A", "IL4R", "FCER2",
  "CD27", "TNFRSF13B", "AIM2",
  "MZB1", "JCHAIN","PRDM1", "IRF4", "XBP1"
), group.by = "seurat_clusters")+RotatedAxis()

seu@active.ident = seu$seurat_clusters
seu = RenameIdents(seu,
                   "0" = "Bn",
                   "1" = "Bn",
                   "2" = "Bm",
                   "3" = "Bm",
                   "4" = "Bm",
                   "5" = "Bn",
                   "6" = "Bm",
                   "7" = "ASC"
)
seu$celltype2 = seu@active.ident

DotPlot(seu, c(
  "IGHD", "TCL1A", "IL4R", "FCER2",
  "CD27", "TNFRSF13B", "AIM2",
  "MZB1", "JCHAIN","PRDM1", "IRF4", "XBP1"
), group.by = "celltype2")+RotatedAxis()
ggsave("5_Dotplot_B细胞亚群注释.pdf", width = 5, height = 3)

dim(seu)
qsave(seu, "B_去杂.qs")

rm(seu); gc()

seu = qread("5_最终的每种细胞分开/NK_T.qs")

seu<-NormalizeData(seu) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50) %>%
  RunHarmony("Patient") %>%
  FindNeighbors(dims = 1:15, reduction = "harmony") %>%
  FindClusters(resolution = 1) %>%
  RunUMAP(dims = 1:15, reduction = "harmony")

DimPlot(seu, group.by = "Month", label = T, raster = T)+
  theme_classic(base_size = 14)
ggsave("UMAP.pdf", width = 8, height = 8)

p1 = DotPlot(seu, c("CD3D", "CD3E", "CD4", "CD8A", "NKG7", "FCGR3A", "NCAM1"))+
  RotatedAxis()
p2 = DimPlot(seu, group.by = "seurat_clusters", label = T, raster = T)+
  theme_classic(base_size = 14)+
  NoLegend()
p1 | p2

nk_clusters = c(5,6,7,17)
nk = seu[,seu$seurat_clusters %in% nk_clusters]
cd8_cluster = c(0,2,3,12,13,14,16,18)
cd8 = seu[,seu$seurat_clusters %in% cd8_cluster]
cd4_cluster = c(1,4,8,9,10,11,15,19)
cd4 = seu[,seu$seurat_clusters %in% cd4_cluster]
UMAPPlot(nk, raster = T)
UMAPPlot(cd4, raster = T)
UMAPPlot(cd8, raster = T)

cd4 = NormalizeData(cd4) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50) %>%
  RunHarmony("Patient") %>%
  FindNeighbors(dims = 1:15, reduction = "harmony") %>%
  FindClusters(resolution = 1) %>%
  RunUMAP(dims = 1:15, reduction = "harmony")
DimPlot(cd4, group.by = "Patient", label = T, raster = T)
DimPlot(cd4, group.by = "Month", label = T, raster = T)

marker_list <- list(
  T_c = c("CD3D", "CD3E"),
  CD4 = c("CD4"),
  CD8 = c("CD8A", "CD8B"),
  NKT = c("TRDC", "KIR","ZBTB16","KLRB1"),
  Naive = c("TCF7","SELL","LEF1","CCR7"),
  Cytotoxic = c("GZMK","GZMA","GZMB","PRF1","GNLY","NKG7"),
  Exhaustion = c("CTLA4","HAVCR2","LAYN","ENTPD1","TIGIT","LAG3","PDCD1"),
  Costimulatory = c("CD28","ICOS","TNFRSF9","NFRSF14"),
  Resident = c("CD69","ITGAE","CXCR6"),
  Th1 = c("TBX21","IFNG","CXCR3"),
  Th2 = c("GATA3","IL4","IL5","IL13","PTGDR2","CCR4"),
  Th17 = c("RORC","CCR6","IL17A","IL17F","IL22","IL23R"),
  Treg = c("FOXP3","IL2RA","IKZF2","CTLA4"),
  Proliferation = c("MKI67","TOP2A","PCNA"),
  TEM = c("GZMK", "CXCR6")
) %>% unlist() %>% intersect(rownames(seu))

p1 = DotPlot(cd4, marker_list) +
  RotatedAxis()

FeaturePlot(cd4, c("CD4", "GZMB"),raster = T, label = T, blend = TRUE)
p2 = DimPlot(cd4, label = T,raster = T)
p1|p2

cd4@active.ident = cd4$seurat_clusters
cd4 = RenameIdents(cd4,
                   "0" = "T_CD4_NKT",
                   "1" = "T_CD4_NKT",
                   "2" = "T_CD4_naive",
                   "3" = "T_CD4_naive",
                   "4" = "T_CD4_Th2",
                   "5" = "T_CD4_Th1",
                   "6" = "T_CD4_naive",
                   "7" = "T_CD4_Treg",
                   "8" = "T_CD4_naive",
                   "9" = "T_CD4_NKT",
                   "10" = "T_CD8_CTL",
                   "11" = "T_CD4_naive",
                   "12" = "T_CD4_Th17",
                   "13" = "T_CD8_CTL",
                   "14" = "T_CD8_naive",
                   "15" = "T_CD8_naive",
                   "16" = "T_CD4_naive",
                   "17" = "T_CD4_naive",
                   "18" = "T_CD8_CTL",
                   "19" = "T_CD4_NKT",
                   "20" = "T_CD4_naive")
cd4$celltype2 = cd4@active.ident

DimPlot(cd4, group.by = "celltype2", raster = T, label = F)

dim(cd4)
qsave(cd4, "CD4_T_去杂.qs")

cd8 = NormalizeData(cd8) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50) %>%
  RunHarmony("Patient") %>%
  FindNeighbors(dims = 1:15, reduction = "harmony") %>%
  FindClusters(resolution = 1) %>%
  RunUMAP(dims = 1:15, reduction = "harmony")
DimPlot(cd8, group.by = "Patient", label = T, raster = T)
DimPlot(cd8, group.by = "Month", label = T, raster = T)

marker_list <- list(
  T_c = c("CD3D", "CD3E"),
  CD4 = c("CD4"),
  CD8 = c("CD8A", "CD8B"),
  NKT = c("TRDC", "KIR","ZBTB16","KLRB1"),
  Naive = c("TCF7","SELL","LEF1","CCR7"),
  Cytotoxic = c("GZMK","GZMA","GZMB","PRF1","GNLY","NKG7"),
  Exhaustion = c("CTLA4","HAVCR2","LAYN","ENTPD1","TIGIT","LAG3","PDCD1"),
  Costimulatory = c("CD28","ICOS","TNFRSF9","NFRSF14"),
  Resident = c("CD69","ITGAE","CXCR6"),
  Th1 = c("TBX21","IFNG","CXCR3"),
  Th2 = c("GATA3","IL4","IL5","IL13","PTGDR2","CCR4"),
  Th17 = c("RORC","CCR6","IL17A","IL17F","IL22","IL23R"),
  Treg = c("FOXP3","IL2RA","IKZF2","CTLA4"),
  Proliferation = c("MKI67","TOP2A","PCNA"),
  TEM = c("GZMK", "CXCR6")
) %>% unlist() %>% intersect(rownames(seu))

p1 = DotPlot(cd8, marker_list) +
  RotatedAxis()

p2 = DimPlot(cd8, label = T,raster = T, label.box = TRUE)
p1|p2

cd8@active.ident = cd8$seurat_clusters
cd8 = RenameIdents(cd8,
                   "0" = "T_CD8_CTL",
                   "1" = "T_CD8_CTL",
                   "2" = "T_CD8_CTL",
                   "3" = "T_CD8_CTL",
                   "4" = "T_CD8_CTL",
                   "5" = "T_CD8_CTL",
                   "6" = "T_CD8_CTL",
                   "7" = "T_CD8_CTL",
                   "8" = "T_CD8_CTL",
                   "9" = "T_CD8_CTL",
                   "10" = "T_DN_NKT",
                   "11" = "T_CD8_CTL",
                   "12" = "T_DN_NKT",
                   "13" = "T_prolif",
                   "14" = "unknown")
cd8$celltype2 = cd8@active.ident

DimPlot(cd8, group.by = "celltype2", raster = T, label = F)
cd8 = cd8[,cd8$celltype2 != "unknown"]

dim(cd8)
qsave(cd8, "CD8_T_去杂.qs")

nk = NormalizeData(nk) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50) %>%
  RunHarmony("Patient") %>%
  FindNeighbors(dims = 1:15, reduction = "harmony") %>%
  FindClusters(resolution = 1) %>%
  RunUMAP(dims = 1:15, reduction = "harmony")
DimPlot(nk, group.by = "Patient", label = T, raster = T)
DimPlot(nk, group.by = "Month", label = T, raster = T)

marker_list <- c("CD3D", "CD4", "CD8A", "NCAM1", "FCGR3A", "GNLY") %>% intersect(rownames(seu))

p1 = DotPlot(nk, marker_list) +
  RotatedAxis()

p2 = DimPlot(nk, label = T,raster = T, label.box = TRUE)
p1|p2

nk@active.ident = nk$seurat_clusters
nk = RenameIdents(nk,
                  "0" = "NK_CD16",
                  "1" = "NK_CD16",
                  "2" = "NK_CD16",
                  "3" = "NK_CD16",
                  "4" = "T_CD8_CTL",
                  "5" = "NK_CD16",
                  "6" = "NK_CD16",
                  "7" = "T_CD8_CTL",
                  "8" = "NK_CD16",
                  "9" = "NK_CD56",
                  "10" = "NK_CD56",
                  "11" = "NK_CD56",
                  "12" = "NK_CD16")
nk$celltype2 = nk@active.ident

DimPlot(nk, group.by = "celltype2", raster = T, label = F)

dim(nk)
qsave(nk, "NK_去杂.qs")

library(future)
library(ggpubr)

cols <- c("#E6194B", "#3CB44B", "#FFE119", "#0082C8", "#F58231",
          "#911EB4", "#46F0F0", "#F032E6", "#D2F53C", "#FABEBE",
          "#008080", "#E6BEFF", "#AA6E28", "#800000", "#AAFFC3",
          "#808000", "#FFD8B1", "#000080", "#808080",
          "#000000", "#1CE6FF", "#FF34FF", "#FF4A46", "#008941",
          "#006FA6", "#A30059", "#FFDBE5", "#7A4900", "#0000A6")

# Merge annotated subsets
ast = qread("B_去杂.qs")
ex_n = qread("cDC_去杂.qs")
in_n = qread("Mono_Macro_去杂.qs")
mic = qread("Neutrophil_去杂.qs")
oligo1 = qread("CD8_T_去杂.qs")
oligo2 = qread("CD4_T_去杂.qs")
oligo3 = qread("NK_去杂.qs")
opc = qread("pDC_去杂.qs")
vas = qread("PLT_去杂.qs")

seu = merge(ast, list(ex_n, in_n, mic, oligo1,oligo2, oligo3, opc, vas))
rm(ast, ex_n, in_n, mic, oligo1,oligo2, oligo3, opc, vas)

seu = JoinLayers(seu)
gc()
qsave(seu, "7_merge.qs")

seu<-NormalizeData(seu) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(verbose = T) %>%
  RunPCA(npcs = 50)

seu = seu[,!is.na(seu$Patient)]
seu = RunHarmony(seu, group.by.vars = "Patient", verbose = T)

seu <- FindNeighbors(object = seu, dims = 1:20, reduction = "pca")
seu <- FindClusters(object = seu, resolution = 0.5)
seu <- RunUMAP(object = seu, dims = 1:20, reduction = "pca")
DimPlot(seu, group.by = "Patient", raster = T, label = FALSE, cols = cols)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("7_去批次之前的UMAP.pdf", width = 5, height = 5)

seu <- FindNeighbors(object = seu, dims = 1:20, reduction = "harmony")
seu <- FindClusters(object = seu, resolution = 0.5)
seu <- RunUMAP(object = seu, dims = 1:20, reduction = "harmony", cols = cols)
DimPlot(seu, group.by = "Patient", raster = T, label = FALSE)+
  theme_classic(base_size = 14)+
  NoLegend()
ggsave("7_去批次之后的UMAP.pdf", width = 5, height = 5)

qsave(seu, "7_reduction之后.qs")

DimPlot(seu, group.by = "seurat_clusters", raster = T, label = T)+
  theme_classic(base_size = 14)
ggsave("7_cluster_UMAP.pdf", width = 5, height = 5)

DimPlot(seu, group.by = "celltype2", raster = T, label = FALSE, cols = cols)+
  theme_classic(base_size = 14)+
  ggtitle("Minor celltype")+
  NoAxes()
ggsave("7_celltype2_UMAP.pdf", width = 7, height = 5)

DimPlot(seu, group.by = "celltype1", raster = T, label = T, cols = cols)+
  theme_classic(base_size = 14)+
  ggtitle("Major celltype")
ggsave("7_celltype1_UMAP.pdf", width = 6, height = 5)

UMAPPlot(seu, group.by = "Patient", raster = T, cols = cols)+
  NoAxes()
ggsave("7_UMAP_patient.pdf", width = 6, height = 5)

UMAPPlot(seu, group.by = "Sex", raster = T, cols = cols)+
  NoAxes()
ggsave("7_UMAP_sex.pdf", width = 6, height = 5)

UMAPPlot(seu, group.by = "APOE", raster = T, cols = cols)+
  NoAxes()
ggsave("7_UMAP_APOE.pdf", width = 6, height = 5)

UMAPPlot(seu, group.by = "Month", raster = T, cols = cols)+
  NoAxes()
ggsave("7_UMAP_Month.pdf", width = 6, height = 5)

genes <- list(
  B_cells = c('MS4A1', 'CD79A'),
  Plasma_cells = c('JCHAIN', 'MZB1', 'IGHG1'),
  cDC1 = c('CD1C', 'FCER1A'),
  cDC2 = c('XCR1', 'CLEC9A', 'IDO1'),
  Monocytes = c('CD14', 'FCGR3A'),
  Macrophages = c('CD163', 'CD68'),
  Neutrophils = c('CSF3R', 'CXCR2'),
  T_cells = c('CD3D', 'CD8A', 'CD4'),
  NK = c('NKG7'),
  pDCs = c('IL3RA', 'CLEC4C')

)

genes_vec <- unique(unlist(genes, use.names = FALSE))
genes_vec <- genes_vec[genes_vec %in% rownames(seu)]

DotPlot(seu, features = genes_vec,group.by = "celltype1") +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  ) +
  scale_color_paletteer_c(
    "ggthemes::Red-Blue-White Diverging",
    direction = -1
  ) +
  ggtitle(paste0("All cells (n=", ncol(seu), ")"))
ggsave("7_cluster_dotplot.pdf", width = 8, height = 4)

qsave(seu, "7_一次注释完.qs")

dir.create("7_最终的每种细胞分开/")
for(celltype in unique(seu$celltype1)) {
  tmp = subset(seu, celltype1 == celltype)
  qsave(tmp, paste0("7_最终的每种细胞分开/", celltype, ".qs"))
  gc()
}

gc()

# Marker-based validation plots
marker_list_cd4 <- list(
  T_c = c("CD3D", "CD3E"),
  CD4 = c("CD4"),
  CD8 = c("CD8A", "CD8B"),
  Naive = c("TCF7","SELL","LEF1","CCR7"),
  NKT = c("GNLY", "NKG7"),
  Th1 = c("TBX21","IFNG","CXCR3"),
  Th17 = c("RORC","CCR6","IL17A","IL17F","IL22","IL23R"),
  Th2 = c("GATA3","IL4","IL5","IL13","PTGDR2","CCR4"),
  Treg = c("FOXP3","IL2RA","IKZF2","CTLA4")
) %>% unlist() %>% intersect(rownames(seu))

marker_list_cd8 <- list(
  T_c = c("CD3D", "CD3E"),
  CD4 = c("CD4"),
  CD8 = c("CD8A", "CD8B"),
  NKT = c("TRDC", "KIR","ZBTB16","KLRB1"),
  Cytotoxic = c("GZMB","PRF1","GNLY","NKG7"),
  NK = c("FCGR3A", "NCAM1"),
  Naive = c("TCF7","SELL","LEF1","CCR7")
) %>% unlist() %>% intersect(rownames(seu))

cd4 = seu[,seu$celltype2 %in% c("T_CD4_naive", "T_CD4_NKT", "T_CD4_Th1", "T_CD4_Th2", "T_CD4_Th17",
                                "T_CD4_Treg")]
cd8 = seu[,!seu$celltype2 %in% c("T_CD4_naive", "T_CD4_NKT", "T_CD4_Th1", "T_CD4_Th2", "T_CD4_Th17",
                                 "T_CD4_Treg", "T_prolif") & seu$celltype1 == "NK_T"]

DotPlot(cd4, features = marker_list_cd4, group.by = "celltype2") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  ) +
  ggtitle(paste0("CD4 T cells (n=", ncol(cd4), ")"))
ggsave("7_celltype2_dotplot_cd4_t.pdf", width = 8, height = 4)

DotPlot(cd8, features = marker_list_cd8, group.by = "celltype2") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  ) +
  ggtitle(paste0("Other T/NK cells (n=", ncol(cd8), ")"))
ggsave("7_celltype2_dotplot_cd8_t.pdf", width = 8, height = 4)

marker_list_my <- list(
  cDC1 = c('CD1C', 'CD1E', 'FCER1A'),
  cDC2 = c('XCR1', 'CLEC9A', 'IDO1'),
  Classical_monocytes = c('CD14', 'VCAN'),
  Non_Classical_monocytes = c('FCGR3A'),
  pDCs = c('IL3RA', 'CLEC4C', 'LILRB4')

) %>% unlist() %>% intersect(rownames(seu))

my = seu[,seu$celltype1 %in% c("Mono_Macro", "pDC", "cDC")]

DotPlot(my, features = marker_list_my, group.by = "celltype2") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  ) +
  ggtitle(paste0("Myeloid cells (n=", ncol(my), ")"))
ggsave("7_celltype2_dotplot_meyloid.pdf", width = 8, height = 4)
