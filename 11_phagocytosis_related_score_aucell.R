# Phagocytosis/immune score calculation by pseudobulk AUCell.
suppressPackageStartupMessages({
  library(Seurat); library(AUCell); library(Matrix)
  library(tidyverse); library(ggpubr)
})

seu = qs::qread("7_一次注释完.qs")

# Configuration
gmt_file <- 'immune.gmt'
if (!file.exists(gmt_file) && file.exists('immune(1).gmt')) gmt_file <- 'immune(1).gmt'
out_dir <- 'Immune_Pseudobulk_AUCell_unpaired_analysis'
p_adjust_method <- 'none'
adjust_scope <- 'pathway'
min_cells <- 10L
min_samples <- 3L
min_genes <- 3L
auc_fraction <- 0.05
complete_only <- FALSE
hide_ns <- TRUE
label_type <- 'p.adj.signif'
months <- c('0','3','6')
cols <- setNames(c('#E6194B','#3CB44B','#FFE119'), months)
set.seed(123)
stopifnot(exists('seu'), file.exists(gmt_file), all(c('Patient','Month','celltype1','celltype2') %in% colnames(seu[[]])), adjust_scope %in% c('pathway','global','celltype'))
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

# GMT parsing and gene-set matching
lines <- readLines(gmt_file, warn=FALSE)
parts <- strsplit(lines[nzchar(trimws(lines))], '\t', fixed=TRUE)
gene_sets <- setNames(lapply(parts, function(x) {
  g <- trimws(x[-c(1,2)]); unique(g[nzchar(g) & !is.na(g) & !g %in% c('NA','na','NaN')])
}), vapply(parts, function(x) trimws(x[1]), character(1)))
stopifnot(!anyDuplicated(names(gene_sets)))
if (any(grepl('^counts\\.', Layers(seu[['RNA']])))) seu <- JoinLayers(seu, assay='RNA')
expr <- GetAssayData(seu, assay='RNA', layer='counts')
matched <- lapply(gene_sets, intersect, y=rownames(expr))
info <- tibble(Pathway=names(gene_sets), Original_genes=lengths(gene_sets), Matched_genes=lengths(matched)) %>%
  mutate(Match_ratio=Matched_genes/Original_genes, Included=Matched_genes>=min_genes)
write.csv(info, file.path(out_dir,'Gene_set_matching.csv'), row.names=FALSE)
matched <- matched[lengths(matched)>=min_genes]; stopifnot(length(matched)>0)
auc_rank <- max(2L, ceiling(nrow(expr)*auc_fraction))

# Pseudobulk aggregation and AUCell scoring
aggregate_auc <- function(object, groupby) {
  dest <- file.path(out_dir, groupby)
  dir.create(dest, recursive=TRUE, showWarnings=FALSE)
  meta <- object[[]][colnames(expr), , drop=FALSE] %>%
    tibble::rownames_to_column('Cell') %>%
    dplyr::select(Cell, Patient, Month, all_of(groupby))
  names(meta)[names(meta)==groupby] <- 'Celltype'
  meta <- meta %>%
    mutate(Patient=as.character(Patient), Celltype=as.character(Celltype),
           Month=factor(trimws(gsub('[Mm]onths?', '', as.character(Month))),levels=months)) %>%
    filter(!is.na(Patient),nzchar(Patient),!is.na(Celltype),nzchar(Celltype),!is.na(Month)) %>%
    group_by(Patient,Celltype,Month) %>%
    mutate(n_cells=n()) %>% filter(n_cells>=min_cells) %>% ungroup()
  if (!nrow(meta)) return(tibble())
  meta <- meta %>% group_by(Patient,Celltype,Month) %>%
    mutate(PB_ID=paste0('PB_',cur_group_id())) %>% ungroup()
  pb_meta <- meta %>% distinct(PB_ID,Patient,Celltype,Month,n_cells)

  design <- Matrix::sparseMatrix(i=seq_len(nrow(meta)),
                                 j=match(meta$PB_ID,pb_meta$PB_ID),x=1,
                                 dims=c(nrow(meta),nrow(pb_meta)),dimnames=list(meta$Cell,pb_meta$PB_ID))
  pb <- expr[,meta$Cell,drop=FALSE] %*% design
  stopifnot(identical(colnames(pb),pb_meta$PB_ID))
  pb_meta$n_detected <- Matrix::colSums(pb>0)
  pb_meta$total_counts <- Matrix::colSums(pb)
  pb_meta$Included <- pb_meta$n_detected>=auc_rank
  write.csv(pb_meta,file.path(dest,'Pseudobulk_metadata_QC.csv'),row.names=FALSE)
  saveRDS(pb,file.path(dest,'Pseudobulk_counts.rds'))
  pb_meta <- pb_meta[pb_meta$Included,,drop=FALSE]
  if (!nrow(pb_meta)) return(tibble())
  pb <- pb[,pb_meta$PB_ID,drop=FALSE]

  set.seed(123)
  rankings <- AUCell_buildRankings(pb,plotStats=FALSE,verbose=TRUE)
  auc <- AUCell_calcAUC(matched,rankings,aucMaxRank=auc_rank,normAUC=TRUE)
  scores <- as.data.frame(t(getAUC(auc)),optional=TRUE)
  stopifnot(all(pb_meta$PB_ID %in% rownames(scores)))
  scores <- scores[pb_meta$PB_ID,,drop=FALSE]
  saveRDS(scores,file.path(dest,'AUCell_scores.rds'))
  saveRDS(auc,file.path(dest,'AUCell_results.rds'))
  d <- bind_cols(pb_meta, tibble::as_tibble(scores,.name_repair='check_unique')) %>%
    pivot_longer(all_of(colnames(scores)),names_to='Pathway',values_to='Score') %>%
    filter(is.finite(Score))
  if (complete_only) d <- d %>% group_by(Patient,Celltype,Pathway) %>%
    filter(n_distinct(Month)==3) %>% ungroup()
  d
}

# Unpaired Wilcoxon tests
unpaired_auc_test <- function(d) {
  comparisons <- combn(months,2,simplify=FALSE)
  s <- d %>% group_by(Pathway,Celltype) %>% group_modify(~{
    dat <- .x
    purrr::map_dfr(comparisons,function(cp){
      x <- dat$Score[as.character(dat$Month)==cp[1]]
      y <- dat$Score[as.character(dat$Month)==cp[2]]
      n1 <- length(x); n2 <- length(y)
      p <- if(min(n1,n2)<min_samples) NA_real_ else if(length(unique(c(x,y)))==1L) 1 else tryCatch(wilcox.test(x,y,paired=FALSE,exact=FALSE)$p.value,error=function(e) NA_real_)
      tibble(group1=cp[1],group2=cp[2],n_group1=n1,n_group2=n2,median_group1=if(n1) median(x) else NA_real_,median_group2=if(n2) median(y) else NA_real_,median_difference=if(n1&&n2) median(y)-median(x) else NA_real_,p=p)
    })
  }) %>% ungroup()
  if(adjust_scope=='pathway') s <- group_by(s,Pathway)
  if(adjust_scope=='celltype') s <- group_by(s,Pathway,Celltype)
  s %>% mutate(p.adj=p.adjust(p,method=p_adjust_method)) %>% ungroup() %>%
    mutate(p.adj.signif=case_when(is.na(p.adj)~NA_character_,p.adj<=0.0001~'****',p.adj<=0.001~'***',p.adj<=0.01~'**',p.adj<=0.05~'*',TRUE~'ns'))
}

# Visualisation
plot_auc_boxplot <- function(df, stat_df, pathway, celltype_order=NULL, cols=cols_global, hide_ns=TRUE, label_type='p.adj.signif') {
  d <- df %>% filter(Pathway==pathway)
  if(!nrow(d)) return(NULL)
  if(is.null(celltype_order)) celltype_order <- sort(unique(d$Celltype))
  celltype_order <- intersect(celltype_order,unique(d$Celltype))
  if(!length(celltype_order)) return(NULL)
  offset <- setNames(c(-.26,0,.26),months)
  d <- d %>% filter(Celltype %in% celltype_order) %>% mutate(Celltype=factor(Celltype,levels=celltype_order),x_pos=as.integer(Celltype)+unname(offset[as.character(Month)]))
  yr <- diff(range(d$Score)); if(!is.finite(yr)||yr==0) yr <- .01
  ymax <- d %>% group_by(Celltype) %>% summarise(ymax=max(Score),.groups='drop') %>% mutate(Celltype=as.character(Celltype))
  s <- stat_df %>% filter(Pathway==pathway, Celltype %in% celltype_order,!is.na(p.adj))
  if(hide_ns) s <- filter(s,p.adj<=.05)
  s <- s %>% left_join(ymax,by='Celltype') %>% mutate(xmin=match(Celltype,celltype_order)+unname(offset[group1]),xmax=match(Celltype,celltype_order)+unname(offset[group2])) %>%
    group_by(Celltype) %>% arrange(xmax-xmin,group1,.by_group=TRUE) %>% mutate(y.position=ymax+yr*(.08+.12*(row_number()-1))) %>% ungroup()
  s$label <- if(label_type=='p.adj') format.pval(s$p.adj,digits=2,eps=.001) else s$p.adj.signif
  p <- ggplot(d,aes(x_pos,Score)) +
    geom_boxplot(aes(fill=Month,group=interaction(Celltype,Month)),width=.22,alpha=.7,outlier.shape=NA,linewidth=.45) +
    geom_point(aes(fill=Month),shape=21,size=1.8,stroke=.3,alpha=.9) +
    scale_fill_manual(values=cols,breaks=months,labels=paste(months,'Month'),drop=FALSE,name=NULL) +
    scale_x_continuous(breaks=seq_along(celltype_order),labels=celltype_order,expand=expansion(add=.5)) +
    scale_y_continuous(expand=expansion(mult=c(.05,.15))) +
    labs(title=gsub('_',' ',pathway),subtitle=if(p_adjust_method=='none') 'Unpaired Wilcoxon test | unadjusted P' else paste0('Unpaired Wilcoxon test | ',p_adjust_method,' adjustment (',adjust_scope,')'),x=NULL,y='Pseudobulk AUCell score') +
    theme_classic(base_size=14) + theme(plot.title=element_text(face='bold',hjust=.5),plot.subtitle=element_text(size=10,hjust=.5),axis.text.x=element_text(angle=45,hjust=1,vjust=1,colour='black'),axis.text.y=element_text(colour='black'),legend.position='top')
  if(nrow(s)) p <- p+ggpubr::stat_pvalue_manual(s,label='label',xmin='xmin',xmax='xmax',y.position='y.position',tip.length=.01,bracket.size=.4,size=4,inherit.aes=FALSE)
  p
}
cols_global <- cols

run_auc_analysis <- function(object, groupby) {
  dest <- file.path(out_dir,groupby); dir.create(dest,showWarnings=FALSE,recursive=TRUE)
  d <- aggregate_auc(object,groupby)
  if(!nrow(d)) {warning('No eligible observations: ',groupby); return(NULL)}
  s <- unpaired_auc_test(d)
  sig <- s %>% filter(!is.na(p.adj),p.adj<=.05) %>% arrange(p.adj)
  write.csv(d,file.path(dest,'Patient_level_AUCell_scores.csv'),row.names=FALSE)
  write.csv(s,file.path(dest,'Unpaired_Wilcoxon_all_results.csv'),row.names=FALSE)
  write.csv(sig,file.path(dest,'Unpaired_Wilcoxon_significant_results.csv'),row.names=FALSE)
  write.csv(d %>% count(Pathway,Celltype,Month,name='n_patients'),file.path(dest,'Patient_counts.csv'),row.names=FALSE)
  width <- max(8,n_distinct(d$Celltype)*1.15+2)
  plots <- setNames(lapply(unique(d$Pathway),function(pathway){
    p <- plot_auc_boxplot(d,s,pathway,cols=cols,hide_ns=hide_ns,label_type=label_type)
    nm <- gsub('[^A-Za-z0-9_-]','_',pathway)
    ggsave(file.path(dest,paste0(nm,'.pdf')),p,width=width,height=6,limitsize=FALSE)
    ggsave(file.path(dest,paste0(nm,'.png')),p,width=width,height=6,dpi=300,bg='white',limitsize=FALSE)
    p
  }),unique(d$Pathway))
  pdf(file.path(dest,paste0(groupby,'_All_pathways.pdf')),width=width,height=6,onefile=TRUE)
  tryCatch(for(p in plots) print(p),finally=dev.off())
  res <- list(data=d,statistics=s,significant=sig,plots=plots)
  saveRDS(res,file.path(out_dir,paste0('res_',groupby,'.rds')))
  res
}
# Run analyses
res_celltype1 <- run_auc_analysis(seu,'celltype1')
res_celltype2 <- run_auc_analysis(seu,'celltype2')
