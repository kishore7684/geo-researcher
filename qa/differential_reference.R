# QA oracle only; never mounted into the model-generated analysis container.
# Canonical counts have already been independently parsed and filtered in Python.
options(digits=17)
suppressPackageStartupMessages({ library(DESeq2); library(edgeR) })
counts <- read.delim("/inputs/reference_counts.tsv", check.names=FALSE,
                colClasses=c("character",rep("integer", ncol(read.delim("/inputs/reference_counts.tsv",nrows=0))-1)),
                quote="", comment.char="", na.strings=NULL)
m <- read.delim("/inputs/sample_metadata.tsv", colClasses="character",
                check.names=FALSE, quote="", comment.char="", na.strings=NULL)
stopifnot(identical(names(counts)[-1], m$sample_id), !anyDuplicated(counts$gene_id),
          !anyDuplicated(m$biological_unit), length(unique(m$condition))==2)
x <- as.matrix(counts[,-1,drop=FALSE])
rownames(x) <- counts$gene_id
m$condition <- factor(m$condition, levels=unique(m$condition))
stopifnot(all(table(m$condition)>=2), all(rowSums(x)>=10), all(colSums(x)>0))
rownames(m) <- m$sample_id
d <- DESeqDataSetFromMatrix(x, m, ~condition)
d <- DESeq(d, test="Wald", fitType="parametric", sfType="ratio",
           minReplicatesForReplace=Inf, quiet=TRUE)
r <- as.data.frame(results(d, contrast=c("condition",levels(m$condition)[2],levels(m$condition)[1]),
                            alpha=0.05, independentFiltering=FALSE, cooksCutoff=FALSE))
write.table(data.frame(gene_id=rownames(r),r,check.names=FALSE), "/work/deseq2_results.tsv",
            sep="\t", row.names=FALSE, quote=FALSE, na="NA")
g <- DGEList(counts=x,group=m$condition)
g <- calcNormFactors(g,method="TMM")
design <- model.matrix(~condition,data=m)
g <- estimateDisp(g,design,robust=FALSE)
fit <- glmQLFit(g,design,robust=FALSE)
ql <- glmQLFTest(fit,coef=2)
tab <- topTags(ql,n=Inf,sort.by="none",adjust.method="BH")$table
write.table(data.frame(gene_id=rownames(tab),tab,check.names=FALSE), "/work/edger_results.tsv",
            sep="\t", row.names=FALSE, quote=FALSE, na="NA")
writeLines(capture.output(sessionInfo()),"/work/session_info.txt")
