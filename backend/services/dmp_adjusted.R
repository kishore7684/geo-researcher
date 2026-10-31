suppressMessages({library(limma); library(jsonlite)})
d <- commandArgs(trailingOnly=TRUE)[1]
beta <- as.matrix(read.csv(file.path(d,"normalized/beta_matrix.csv"), row.names=1))
ss <- read.csv(file.path(d,"sample_sheet.csv"), stringsAsFactors=FALSE)
s <- ss[ss$group %in% c("patient_t1","patient_t2"), ]
s$chip <- sapply(strsplit(s$basename, "_"), `[`, 2)
s$tp <- factor(ifelse(s$group=="patient_t2","T2","T1"), levels=c("T1","T2"))
s$patient <- factor(s$patient)
beta <- beta[, s$basename]
b <- pmin(pmax(beta, 0.001), 0.999); M <- log2(b/(1-b))
s$gmean <- colMeans(M)

mb <- tapply(colMeans(beta), list(s$patient, s$tp), mean)
gt <- t.test(mb[,"T2"], mb[,"T1"], paired=TRUE)
shift <- list(mean_beta_T1=round(mean(mb[,"T1"]),4), mean_beta_T2=round(mean(mb[,"T2"]),4),
              diff=round(unname(gt$estimate),5), p=signif(gt$p.value,3))

lam <- function(p) median(qchisq(1-p,1))/qchisq(.5,1)
fit_one <- function(label, f) {
  des <- model.matrix(f, data=s)
  ne <- nonEstimable(des)
  if (!is.null(ne)) {
    if ("tpT2" %in% ne) return(list(model=label, error="timepoint not estimable"))
    des <- des[, !(colnames(des) %in% ne), drop=FALSE]
  }
  tt <- topTable(eBayes(lmFit(M, des)), coef="tpT2", number=Inf, sort.by="none")
  list(model=label, n_dropped_cols=length(ne), fdr05=sum(tt$adj.P.Val<.05),
       p001=sum(tt$P.Value<.001), lambda=round(lam(tt$P.Value),2))
}
res <- list(global_shift=shift, models=list(
  fit_one("base",         ~ patient + tp),
  fit_one("+chip",        ~ patient + factor(chip) + tp),
  fit_one("+global_mean", ~ patient + gmean + tp)))
out <- toJSON(res, auto_unbox=TRUE, pretty=TRUE)
writeLines(out, file.path(d, "dmp_adjusted_summary.json")); cat(out)
