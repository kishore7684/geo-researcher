# QA oracle only, not visible to the generated research script.
options(digits=17)
suppressPackageStartupMessages(library(limma))
b <- read.delim(gzfile("/inputs/methylation_betas.tsv.gz"),row.names=1,check.names=FALSE,na.strings="NA")
m <- read.delim("/inputs/sample_metadata.tsv",colClasses="character",check.names=FALSE)
stopifnot(identical(colnames(b),m$sample_id), !anyDuplicated(rownames(b)))
x <- as.matrix(b)
stopifnot(all(is.na(x)|(x>=0 & x<=1)))
q <- data.frame(sample_id=colnames(x),n_observed=colSums(!is.na(x)),n_missing=colSums(is.na(x)),
                mean_beta=colMeans(x,na.rm=TRUE))
write.table(q,"/work/methylation_qc.tsv",sep="\t",quote=FALSE,row.names=FALSE)
cl <- pmin(pmax(x,1e-6),1-1e-6)
mv <- log2(cl/(1-cl))
keep <- complete.cases(mv) & apply(mv,1,function(v) length(unique(v))>1)
x <- x[keep,,drop=FALSE]; mv <- mv[keep,,drop=FALSE]
group <- factor(m$condition,levels=c("control","case"))
design <- model.matrix(~group)
fit <- eBayes(lmFit(mv,design),trend=FALSE,robust=FALSE)
t <- topTable(fit,coef=2,number=Inf,sort.by="none",adjust.method="BH")
t <- t[rownames(x),,drop=FALSE]
a <- rowMeans(x[,group=="control",drop=FALSE]);c <- rowMeans(x[,group=="case",drop=FALSE])
out <- data.frame(probe_id=rownames(x),mean_beta_control=a,mean_beta_case=c,delta_beta=c-a,
                  logFC_M=t$logFC,t=t$t,p_value=t$P.Value,fdr=t$adj.P.Val)
write.table(out,"/work/dmp_results.tsv",sep="\t",quote=FALSE,row.names=FALSE,na="NA")
writeLines(capture.output(sessionInfo()),"/work/session_info.txt")
