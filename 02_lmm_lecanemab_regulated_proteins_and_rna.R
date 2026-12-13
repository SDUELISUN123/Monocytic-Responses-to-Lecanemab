# LMM detection of lecanemab-regulated proteins and transcripts.
# Input configuration
files <- c(RNA = "transcriptome.csv", Protein = "proteome.csv")
input_scale <- c(RNA = "linear", Protein = "log2")
offset <- c(RNA = 0, Protein = 0)
groups <- c("usual-care", "lecanemab")
visits <- c("V0", "V1")
joint_BH <- TRUE
out <- "LMM_results"

library(lme4)
library(lmerTest)
read_data <- function(path) {
  read.csv(path, check.names = FALSE, colClasses = "character",
           na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM")
}
# Metadata validation
m <- read_data("metadata.csv")
required <- c("SampleID","UID","group","visit","age","sex")
stopifnot(all(required %in% names(m)), !anyDuplicated(names(m)))
m <- m[, required]
m[] <- lapply(m, trimws)
stopifnot(!anyNA(m), all(nzchar(unlist(m))), !anyDuplicated(m$SampleID),
          all(m$group %in% groups), all(m$visit %in% visits),
          !anyDuplicated(m[c("UID","visit")]))
m$age <- as.numeric(m$age)
m$sex <- factor(m$sex)
stopifnot(all(is.finite(m$age)), nlevels(m$sex) == 2)
for (v in c("group","sex")) {
  if (any(tapply(m[[v]], m$UID, function(x) length(unique(x))) > 1))
    stop("Inconsistent ", v, " within UID")
}
m$group <- factor(m$group, levels = groups, labels = c("Control","Lec"))
m$visit <- factor(m$visit, levels = visits, labels = c("V0","V1"))
m$UID <- factor(m$UID)

# Mixed-model fit per feature
fit_one <- function(y, meta, id, omic) {
  keep <- !is.na(y)
  d <- droplevels(meta[keep, , drop = FALSE])
  y <- y[keep]
  notes <- character()
  ans <- data.frame(Omic = omic, Feature = id, N = length(y),
                    Participants = nlevels(d$UID), Paired = sum(table(d$UID)==2),
                    Term = c("group","visit","age","sex","group:visit"),
                    Beta = NA_real_, SE = NA_real_, df = NA_real_,
                    t = NA_real_, P = NA_real_, Singular = NA, Status = "OK")
  tryCatch(withCallingHandlers({
    if (length(y)<2 || !all(is.finite(y)) || sd(y)==0) stop("Invalid or constant outcome")
    if (any(vapply(d[c("group","visit","sex")], nlevels, integer(1)) != 2) ||
        any(table(d$group,d$visit)==0)) stop("Missing factor level or group-visit cell")
    for (v in c("group","visit","sex")) contrasts(d[[v]]) <- contr.treatment(levels(d[[v]]))
    d$expression_level <- as.numeric(scale(y))
    X <- model.matrix(~ group * visit + age + sex, d)
    if (qr(X)$rank < ncol(X)) stop("Rank-deficient design")
    fit <- lmerTest::lmer(expression_level ~ group * visit + age + sex + (1 | UID),
                          data = d, REML = TRUE, na.action = na.fail)
    if (!inherits(fit,"lmerModLmerTest")) stop("Satterthwaite inference unavailable")
    b <- coef(summary(fit, ddf = "Satterthwaite"))
    stopifnot(identical(rownames(b), colnames(X)), rownames(b)[6]=="groupLec:visitV1")
    ans[,c("Beta","SE","df","t","P")] <- b[-1,c("Estimate","Std. Error","df","t value","Pr(>|t|)")]
    ans$Singular <- lme4::isSingular(fit)
    if (length(notes)) ans$Status <- paste(unique(notes), collapse = " | ")
    ans
  }, warning = function(w) {
    notes <<- c(notes, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    ans$Status <- paste("ERROR", conditionMessage(e))
    ans
  })
}

# Per-omics processing
run_omic <- function(k) {
  a <- read_data(files[[k]])
  ids <- a[[1]]
  samples <- names(a)[-1]
  stopifnot(length(ids)>0, !anyNA(ids), !anyDuplicated(ids), length(samples)>0,
            !anyDuplicated(samples), all(samples %in% m$SampleID))
  meta <- m[match(samples,m$SampleID), ]
  raw <- as.matrix(a[-1])
  z <- matrix(as.numeric(raw), nrow = length(ids))
  if (any(is.na(z) & !is.na(raw)) || any(is.infinite(z))) stop(k, " expression matrix contains invalid values")
  if (input_scale[[k]] == "linear") {
    z <- z + offset[[k]]
    if (any(z <= 0, na.rm = TRUE)) stop(k, " check non-positive values and pseudo-count before log2")
    z <- log2(z)
  } else if (input_scale[[k]] != "log2") stop("Unknown scale")
  do.call(rbind, lapply(seq_along(ids), function(i) {
    fit_one(z[i,], meta, ids[i], k)
  }))
}
# Combine results, control FDR and export
res <- do.call(rbind, lapply(names(files), run_omic))
if (!any(is.finite(res$P))) warning("No model returned a P value; check Status")
family_id <- if (joint_BH) res$Term else interaction(res$Omic,res$Term)
res$FDR <- ave(res$P, family_id, FUN = function(p) p.adjust(p, method = "BH", n = sum(!is.na(p))))
res$Significant <- !is.na(res$FDR) & res$FDR < 0.05
primary <- subset(res, Term == "group:visit")
primary <- primary[order(primary$FDR,primary$P),]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x,name) write.csv(x,file.path(out,name),row.names = FALSE)
save_csv(res,"all_fixed_effects.csv")
save_csv(primary,"interaction.csv")
save_csv(subset(primary,Significant),"interaction_FDR_lt_0.05.csv")
save_csv(subset(primary, Status != "OK" | Singular | is.na(P)), "diagnostics.csv")
capture.output(list(files=files,input_scale=input_scale,offset=offset,groups=groups,
                    visits=visits,sex_levels=levels(m$sex),joint_BH=joint_BH),
               sessionInfo(), file=file.path(out,"run_info.txt"))
