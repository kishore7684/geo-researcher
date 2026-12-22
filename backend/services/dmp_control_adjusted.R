suppressMessages({library(limma); library(jsonlite)})
d <- commandArgs(trailingOnly=TRUE)[1]
beta <- as.matrix(read.csv(file.path(d,"normalized/beta_matrix.csv"), row.names=1))
ss <- read.csv(file.path(d,"sample_sheet.csv"), stringsAsFactors=FALSE)
s <- ss[ss$group %in% c("patient_t1","control"), ]
s$chip <- sapply(strsplit(s$basename, "_"), `[`, 2)
s$grp <- factor(ifelse(s$group=="patient_t1","T1","control"), levels=c("control","T1"))
beta <- beta[, s$basename]
b <- pmin(pmax(beta, 0.001), 0.999); M <- log2(b/(1-b)); s$gmean <- colMeans(M)
lam <- function(p) median(qchisq(1-p,1))/qchisq(.5,1)
fit_one <- function(label, f) {
  tt <- topTable(eBayes(lmFit(M, model.matrix(f, data=s))), coef="grpT1", number=Inf, sort.by="none")
  list(model=label, fdr05=sum(tt$adj.P.Val<.05), p001=sum(tt$P.Value<.001), lambda=round(lam(tt$P.Value),2))
}
res <- list(models=list(
  fit_one("age",                  ~ age + grp),
  fit_one("age+chip",             ~ age + factor(chip) + grp),
  fit_one("age+chip+global_mean", ~ age + factor(chip) + gmean + grp)))
out <- toJSON(res, auto_unbox=TRUE, pretty=TRUE)
writeLines(out, file.path(d, "dmp_control_adjusted_summary.json")); cat(out)
