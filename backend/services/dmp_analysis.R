suppressMessages({library(limma); library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
d <- args[1]
beta <- as.matrix(read.csv(file.path(d,"normalized/beta_matrix.csv"), row.names=1))
ss <- read.csv(file.path(d,"sample_sheet.csv"), stringsAsFactors=FALSE)
rownames(ss) <- ss$basename
stopifnot(all(ss$basename %in% colnames(beta)))
beta <- beta[, ss$basename]

# clamp before logit so we don't silently drop probes
b <- pmin(pmax(beta, 0.001), 0.999)
M <- log2(b/(1-b))

run <- function(name, keep, design_fn) {
  s <- ss[keep,]; m <- M[, s$basename]; bt <- beta[, s$basename]
  design <- design_fn(s)
  fit <- eBayes(lmFit(m, design))
  coef <- ncol(design)                     # effect of interest is last column
  tt <- topTable(fit, coef=coef, number=Inf, sort.by="P")
  tt$probe <- rownames(tt)
  # delta-beta for interpretability
  g <- s$.cmp
  tt$delta_beta <- rowMeans(bt[tt$probe, g==levels(g)[2], drop=FALSE]) -
                   rowMeans(bt[tt$probe, g==levels(g)[1], drop=FALSE])
  write.csv(tt, file.path(d, paste0("dmp_", name, ".csv")), row.names=FALSE)
  list(name=name, n_samples=nrow(s),
       fdr05=sum(tt$adj.P.Val<0.05),
       fdr05_dbeta05=sum(tt$adj.P.Val<0.05 & abs(tt$delta_beta)>0.05),
       p001=sum(tt$P.Value<0.001),
       top=tt$probe[1], top_fdr=signif(tt$adj.P.Val[1],3),
       lambda=median(qchisq(1-tt$P.Value,1))/qchisq(0.5,1))  # inflation check
}

res <- list()

# A) paired T1 vs T2: patient as blocking factor
keepA <- ss$group %in% c("patient_t1","patient_t2") 
sA <- ss[keepA,]
ss$.cmp <- factor(ifelse(ss$group=="patient_t2","T2","T1"), levels=c("T1","T2"))
res$paired <- run("T1_vs_T2_paired", keepA, function(s)
  model.matrix(~ factor(patient) + .cmp, data=s))

# B) T1 vs control, adjusted for age and sex
keepB <- ss$group %in% c("patient_t1","control")
ss$.cmp <- factor(ifelse(ss$group=="patient_t1","T1","control"), levels=c("control","T1"))
res$t1_vs_ctrl <- run("T1_vs_control", keepB, function(s)
  { f <- "~ age"; if (length(unique(s$sex)) > 1) f <- paste(f, "+ factor(sex)"); model.matrix(as.formula(paste(f, "+ .cmp")), data=s) })

writeLines(toJSON(res, auto_unbox=TRUE, pretty=TRUE), file.path(d,"dmp_summary.json"))
cat(toJSON(res, auto_unbox=TRUE, pretty=TRUE))
