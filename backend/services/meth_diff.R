suppressMessages({library(limma); library(jsonlite)})
args <- commandArgs(TRUE)
a <- as.list(setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args)))
get <- function(k, def) if (!is.null(a[[k]]) && nzchar(a[[k]])) a[[k]] else def
dir <- path.expand(a$dir); wd <- a$wd
group_col <- a$group_col; ga <- a$group_a; gb <- a$group_b
block <- get("block_col", ""); covs <- trimws(strsplit(get("covariates", ""), ",")[[1]]); covs <- covs[nzchar(covs)]
ss <- read.csv(file.path(dir, "sample_sheet.csv"), stringsAsFactors=FALSE, check.names=FALSE)
beta <- as.matrix(read.csv(file.path(dir, "derived", "beta_matrix.csv"), row.names=1, check.names=FALSE))
bad <- setdiff(c(group_col, if (nzchar(block)) block, covs), names(ss))
if (length(bad)) stop("sample sheet has no column: ", paste(bad, collapse=", "))
s <- ss[ss[[group_col]] %in% c(ga, gb), ]
if (!all(s$gsm %in% colnames(beta))) stop("some samples are missing from the beta matrix")
beta <- beta[, s$gsm]
grp <- factor(ifelse(s[[group_col]] == gb, "B", "A"), levels=c("A", "B"))
n_a <- sum(grp == "A"); n_b <- sum(grp == "B")
if (min(n_a, n_b) < 2) stop("need at least 2 samples per group")
D <- data.frame(row.names=s$gsm); dropped <- character(0)
if (nzchar(block)) D$blk <- factor(s[[block]])
for (cv in covs) {
  v <- s[[cv]]
  if (length(unique(v)) < 2) { dropped <- c(dropped, paste0(cv, " (single value)")); next }
  D[[cv]] <- if (is.numeric(v)) v else factor(v)
}
D$grp_ab <- grp
des <- model.matrix(~ ., D)
ne <- nonEstimable(des)
if (!is.null(ne)) {
  if ("grp_abB" %in% ne) stop("group is perfectly confounded with another term: ", paste(ne, collapse=", "))
  dropped <- c(dropped, paste0(ne, " (collinear, absorbed by other terms)"))
  des <- des[, !(colnames(des) %in% ne), drop=FALSE]
}
rdf <- nrow(des) - ncol(des)
if (rdf < 3) stop("too few residual degrees of freedom: ", rdf)
b <- pmin(pmax(beta, 0.001), 0.999); M <- log2(b / (1 - b))
tt <- topTable(eBayes(lmFit(M, des)), coef="grp_abB", number=Inf, sort.by="none")
tt$probe <- rownames(tt)
tt$delta_beta <- rowMeans(beta[, grp == "B", drop=FALSE]) - rowMeans(beta[, grp == "A", drop=FALSE])
write.csv(tt[order(tt$P.Value), c("probe", "logFC", "delta_beta", "P.Value", "adj.P.Val")],
          file.path(wd, "dmp.csv"), row.names=FALSE)
sig <- tt$adj.P.Val < 0.05
png(file.path(wd, "volcano.png"), 900, 700)
plot(tt$delta_beta, -log10(tt$P.Value), pch=20, cex=.3, xlab=paste("delta beta:", gb, "-", ga), ylab="-log10 p",
     col=ifelse(sig & abs(tt$delta_beta) > .1, ifelse(tt$delta_beta > 0, "red", "blue"), "grey")); invisible(dev.off())
png(file.path(wd, "pval_hist.png"), 700, 500); hist(tt$P.Value, breaks=50, main="p-value histogram", xlab="p"); invisible(dev.off())
out <- list(group_col=group_col, group_a=ga, group_b=gb, n_a=n_a, n_b=n_b, paired=nzchar(block),
            covariates_requested=as.list(covs), dropped=as.list(dropped), residual_df=rdf, n_probes=nrow(tt),
            fdr05=sum(sig), fdr05_db01=sum(sig & abs(tt$delta_beta) > .1), fdr05_db02=sum(sig & abs(tt$delta_beta) > .2),
            p001=sum(tt$P.Value < .001), lambda=round(median(qchisq(1 - tt$P.Value, 1)) / qchisq(.5, 1), 2))
writeLines(toJSON(out, auto_unbox=TRUE, pretty=TRUE), file.path(wd, "dmp_summary.json"))
