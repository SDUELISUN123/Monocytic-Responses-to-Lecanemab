# Olink paired differential analysis of NPX protein levels.
# Input configuration
input <- "data.xlsx"
sheet <- 1
metadata <- "metadata.csv"
target_group <- NULL
visits <- c("V0", "V1")
protein_col <- "Assay"
out <- "Olink_paired_results"

# Input readers
read_table <- function(path, sheet=1) {
  if (tolower(tools::file_ext(path)) %in% c("xlsx","xls")) {
    z <- as.data.frame(readxl::read_excel(path, sheet=sheet, col_types="text"))
  } else {
    z <- read.csv(path, colClasses="character", check.names=FALSE,
                  fileEncoding="UTF-8-BOM")
  }
  z[] <- lapply(z,trimws)
  z
}
x <- read_table(input,sheet)
stopifnot(all(c(protein_col,"NPX") %in% names(x)), length(visits)==2,
          !anyDuplicated(visits))
if (!all(c("UID","visit") %in% names(x)) ||
    (!is.null(target_group) && !"group" %in% names(x))) {
  m <- read_table(metadata)
  stopifnot("SampleID" %in% names(x), "SampleID" %in% names(m),
            !anyDuplicated(m$SampleID), !anyNA(x$SampleID), all(nzchar(x$SampleID)))
  idx <- match(x$SampleID,m$SampleID)
  if (anyNA(idx)) stop("Some SampleIDs were not matched; check metadata or remove QC samples")
  for (v in intersect(c("UID","visit","group"),names(m))) {
    if (v %in% names(x) && !identical(x[[v]],m[[v]][idx])) stop("Inconsistent values: ",v)
    x[[v]] <- m[[v]][idx]
  }
}
stopifnot(all(c("UID","visit") %in% names(x)))
x <- x[x$visit %in% visits,,drop=FALSE]
if (!is.null(target_group)) {
  stopifnot("group" %in% names(x),length(target_group)==1)
  x <- x[x$group %in% target_group,,drop=FALSE]
} else if ("group" %in% names(x) && length(unique(x$group))>1) {
  stop("Multiple groups detected; set target_group")
}
if (!all(visits %in% x$visit)) stop("Requested visits are missing; check visits and group")
x$Protein <- x[[protein_col]]
if (anyNA(x$UID) || anyNA(x$Protein) || any(!nzchar(x$UID) | !nzchar(x$Protein)))
  stop("Missing UID or protein ID")
if (anyDuplicated(x[c("Protein","UID","visit")]))
  stop("Duplicate records for one protein, UID and visit")

x$NPX[x$NPX %in% c("", "NA", "NaN")] <- NA_character_
value <- suppressWarnings(as.numeric(x$NPX))
if (any(is.na(value) & !is.na(x$NPX)) || any(is.infinite(value)))
  stop("NPX contains non-numeric or infinite values")
x$NPX <- value

# Paired analysis per protein
analyse <- function(z) {
  a <- z[z$visit==visits[1],c("UID","NPX")]
  b <- z[z$visit==visits[2],c("UID","NPX")]
  pair <- na.omit(merge(a,b,by="UID",suffixes=c("_BL","_FU")))
  delta <- pair$NPX_FU - pair$NPX_BL
  n <- length(delta)
  r <- data.frame(Protein=z$Protein[1], N_pairs=n,
                  Mean_baseline=if(n>0) mean(pair$NPX_BL) else NA_real_,
                  Mean_followup=if(n>0) mean(pair$NPX_FU) else NA_real_,
                  Mean_change=if(n>0) mean(delta) else NA_real_,
                  SD_change=sd(delta), Cohen_dz=NA_real_, t=NA_real_,
                  df=NA_real_, P=NA_real_, Status="OK")
  if (n<2) {
    r$Status <- "Insufficient pairs"
  } else if (r$SD_change==0) {
    r$Status <- "Zero SD of differences"
  } else {
    r$Cohen_dz <- mean(delta)/sd(delta)
    test <- tryCatch(t.test(pair$NPX_FU,pair$NPX_BL,paired=TRUE,
                            alternative="two.sided"),error=function(e) e)
    if (inherits(test,"error")) {
      r$Status <- conditionMessage(test)
    } else {
      r$t <- unname(test$statistic)
      r$df <- unname(test$parameter)
      r$P <- test$p.value
      stopifnot(isTRUE(all.equal(r$t,r$Cohen_dz*sqrt(n),tolerance=1e-7)))
    }
  }
  r
}
res <- do.call(rbind,lapply(split(x,x$Protein),analyse))
valid <- is.finite(res$P)
# Multiple-testing correction and export
res$FDR <- NA_real_
res$FDR[valid] <- p.adjust(res$P[valid],method="BH")
res$Significant <- valid & res$P < 0.05
res <- res[order(res$P,res$Protein,na.last=TRUE),]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(res,file.path(out,"Olink_paired_all.csv"),row.names=FALSE)
write.csv(subset(res,Significant),file.path(out,"Olink_paired_nominal_P_lt_0.05.csv"),
          row.names=FALSE)
