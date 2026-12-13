# KEGG pathway enrichment for RNA, protein and LRARG gene lists.
# Input configuration
files <- c(RNA="Lec_genes.csv", Protein="Lec_proteins.csv", LRARGs="LRARGs.csv")
id_type <- c(RNA="SYMBOL", Protein="SYMBOL", LRARGs="SYMBOL")

background <- c(RNA=NA_character_, Protein=NA_character_, LRARGs=NA_character_)
out <- "KEGG_results"
min_size <- 10
max_size <- 500

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})
if (as.character(packageVersion("clusterProfiler")) != "4.18.4")
  warning("clusterProfiler version differs from 4.18.4 reported in Methods")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
capture.output(Sys.Date(), list(files=files, id_type=id_type,
                                background=background, min_size=min_size, max_size=max_size),
               sessionInfo(), file=file.path(out,"run_info.txt"))

read_csv <- function(f) read.csv(f, colClasses="character", check.names=FALSE,
                                 fileEncoding="UTF-8-BOM")
clean <- function(x) {
  x <- trimws(as.character(x))
  unique(x[!is.na(x) & nzchar(x)])
}

# Identifier mapping
map_ids <- function(x, type, path) {
  x <- clean(x)
  if (!length(x)) stop("Empty list; check the input or filtering threshold")
  if (type == "ENTREZID") {
    if (any(!grepl("^[0-9]+$", x))) stop("ENTREZID must be numeric")
    tab <- data.frame(ID=x, ENTREZID=x)
  } else {
    valid <- intersect(x, AnnotationDbi::keys(org.Hs.eg.db, keytype=type))
    if (!length(valid)) stop("No mappable IDs; check id_type and input file")
    z <- AnnotationDbi::select(org.Hs.eg.db, keys=valid, keytype=type, columns="ENTREZID")
    tab <- merge(data.frame(ID=x), z, by.x="ID", by.y=type, all.x=TRUE)
  }

  write.csv(tab,path,row.names=FALSE)
  clean(tab$ENTREZID)
}

# KEGG enrichment per gene set
run_kegg <- function(k) {
  folder <- file.path(out,k)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  dest <- function(name) file.path(folder,name)
  bg <- NULL

  fg <- read_csv(files[[k]])[[1]]
  if (!is.na(background[[k]])) bg <- read_csv(background[[k]])[[1]]

  genes <- map_ids(fg,id_type[[k]],dest("input_mapping.csv"))
  universe <- NULL
  if (!is.null(bg)) {
    universe <- map_ids(bg,id_type[[k]],dest("background_mapping.csv"))
    if (!all(genes %in% universe)) stop("Background does not cover all mapped target genes")
  }
  if (!length(genes)) stop("No usable Entrez ID")
  fit <- clusterProfiler::enrichKEGG(
    gene=genes, organism="hsa", keyType="ncbi-geneid", universe=universe,
    pvalueCutoff=1, pAdjustMethod="BH", qvalueCutoff=1,
    minGSSize=min_size, maxGSSize=max_size, use_internal_data=FALSE
  )
  saveRDS(fit,dest("KEGG.rds"))
  if (is.null(fit)) stop("No KEGG result; check mapping, background and pathway size range")

  res <- fit@result
  stopifnot(all(c("pvalue","p.adjust","qvalue","geneID") %in% names(res)))
  if (anyNA(res$qvalue)) warning(k, " some or all q-values could not be estimated; NA retained")
  if (nrow(res)) {
    ids <- strsplit(as.character(res$geneID),"/",fixed=TRUE)
    keys <- unique(unlist(ids))
    symbols <- AnnotationDbi::mapIds(org.Hs.eg.db,keys=keys,column="SYMBOL",
                                     keytype="ENTREZID",multiVals="first")
    res$Symbols <- vapply(ids,function(x) {
      s <- unname(symbols[x])
      s[is.na(s)] <- x[is.na(s)]
      paste(s,collapse="/")
    },character(1))
  }
  res <- res[order(res$p.adjust,res$pvalue),,drop=FALSE]
  write.csv(res,dest("KEGG_all.csv"),row.names=FALSE)
  write.csv(subset(res,p.adjust < 0.05),dest("KEGG_BH_lt_0.05.csv"),row.names=FALSE)
  write.csv(subset(res,qvalue < 0.05),dest("KEGG_q_lt_0.05.csv"),row.names=FALSE)
  "OK"
}
# Run across gene sets and export
status <- vapply(names(files),function(k)
  tryCatch(run_kegg(k),error=function(e) conditionMessage(e)),character(1))
write.csv(data.frame(Set=names(status),Status=status),file.path(out,"status.csv"),row.names=FALSE)
if (any(status!="OK")) stop("Some analyses did not finish; check status.csv")
