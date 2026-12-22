"""Explicit, accession-independent two-group DESeq2 workflow (research use)."""
import json

PREFIX = "DESeq2 verified two-group: "

def requested(objective):
    return objective.strip().casefold().startswith(PREFIX.casefold())

def contrast_for(objective, design):
    """Match exact reviewed group names, not guessed labels or free-text intent."""
    if any(set(row)-{'sample_id','condition','biological_unit'} for row in design):
        raise ValueError('Verified two-group workflow accepts only the three reviewed metadata columns; additional covariates require a reviewed custom design.')
    groups = sorted({r['condition'] for r in design})
    pairs = [(a,b) for a in groups for b in groups if a != b
             and objective.strip() == PREFIX+a+' vs '+b]
    if len(pairs) != 1:
        raise ValueError('Use exact objective: DESeq2 verified two-group: TREATMENT vs CONTROL (reviewed condition labels, case-sensitive).')
    if any(any(ord(c)<32 or ord(c)>126 for c in x) for x in pairs[0]):
        raise ValueError('Verified contrast labels must be printable ASCII.')
    return pairs[0]

def analysis_code(contrast):
    treatment, control = contrast
    return 'treatment <- '+json.dumps(treatment)+'\ncontrol <- '+json.dumps(control)+'\n'+ANALYSIS

ANALYSIS = r'''
suppressPackageStartupMessages(library(DESeq2))
counts <- read.delim("/previous/preprocess/counts.tsv", row.names=1, check.names=FALSE,
                     quote="", comment.char="", na.strings=NULL)
m <- read.delim("/inputs/sample_metadata.tsv", colClasses="character", check.names=FALSE,
                quote="", comment.char="", na.strings=NULL, fileEncoding="UTF-8-BOM")
stopifnot(!anyDuplicated(m$sample_id), setequal(m$sample_id,colnames(counts)),
          !anyDuplicated(m$biological_unit), all(nzchar(m$biological_unit)))
m <- m[m$condition %in% c(control,treatment),,drop=FALSE]
m$condition <- factor(m$condition,levels=c(control,treatment))
stopifnot(all(table(m$condition)>=2L))
rownames(m) <- m$sample_id
x <- as.matrix(counts[,m$sample_id,drop=FALSE])
stopifnot(identical(colnames(x),rownames(m)),is.numeric(x),all(is.finite(x)),
          all(x>=0),all(x==floor(x)),all(x<=.Machine$integer.max),
          all(colSums(x)>0))
keep <- rowSums(x)>=10
stopifnot(sum(keep)>0)
dds <- DESeqDataSetFromMatrix(x[keep,,drop=FALSE],m,~condition)
dds <- DESeq(dds)
res <- as.data.frame(results(dds,contrast=c("condition",treatment,control),alpha=0.05))
res <- data.frame(gene_id=rownames(res),res,check.names=FALSE)
res <- res[order(res$padj,na.last=TRUE),,drop=FALSE]
write.table(res,"/work/deseq2_results.tsv",sep="\t",quote=FALSE,row.names=FALSE)
writeLines(c("Research-use-only; independently review study and results.",
 "Design: ~ condition; two selected groups only.",
 paste("Contrast:",treatment,"vs",control),
 paste("Sample counts:",paste(names(table(m$condition)),table(m$condition),collapse="; ")),
 paste("Samples:",paste(m$sample_id,collapse=", ")),
 paste("Genes before filter:",nrow(x)),paste("Genes after total-count >= 10 filter:",sum(keep)),
 "DESeq2 default normalization and dispersion fitting; Wald test; BH adjustment; alpha=0.05.",
 "Biological units are researcher-reviewed assertions; independence and batch effects not independently verified.",
 "Small replicate counts limit power; unmodeled confounding may bias estimates."),
 "/work/methods.txt")
writeLines(capture.output(sessionInfo()),"/work/session_info.txt")
# Optional diagnostics: keep the valid primary analysis if a plot cannot be produced.
diagnostic <- function(filename, draw) {
  target <- file.path("/work", filename)
  previous_device <- dev.cur()
  tryCatch({
    png(target, width=1100, height=850, res=130)
    draw()
    dev.off()
  }, error=function(e) {
    if (dev.cur()!=previous_device) dev.off()
    if (file.exists(target)) unlink(target)
    cat(filename, ": ", conditionMessage(e), "\n", file="/work/diagnostic_warnings.txt", append=TRUE, sep="")
  })
}
diagnostic("ma.png", function() {
  ok <- is.finite(res$baseMean) & res$baseMean>0 & is.finite(res$log2FoldChange)
  plot(res$baseMean[ok],res$log2FoldChange[ok],log="x",pch=16,cex=.5,
       col=ifelse(!is.na(res$padj[ok]) & res$padj[ok]<.05,"#b91c1c","#94a3b8"),
       xlab="Mean normalized count",ylab="log2 fold change",main="MA plot")
  abline(h=0,lty=2)
})
transformed <- tryCatch(assay(varianceStabilizingTransformation(dds,blind=TRUE)),
  error=function(e) {
    cat("VST unavailable: ",conditionMessage(e),"\n",file="/work/diagnostic_warnings.txt",append=TRUE,sep="")
    NULL
  })
if (!is.null(transformed)) {
  variable <- apply(transformed,1,var)
  eligible <- which(is.finite(variable) & variable>0)
  eligible <- eligible[order(variable[eligible],decreasing=TRUE)]
  if (length(eligible)>=2) {
    diagnostic("pca.png", function() {
      pcs <- prcomp(t(transformed[head(eligible,500),,drop=FALSE]),center=TRUE,scale.=FALSE)
      explained <- 100*pcs$sdev^2/sum(pcs$sdev^2)
      group_col <- c("#2563eb","#dc2626")[as.integer(m$condition)]
      plot(pcs$x[,1],pcs$x[,2],pch=19,col=group_col,
           xlab=sprintf("PC1 (%.1f%%)",explained[1]),
           ylab=sprintf("PC2 (%.1f%%)",explained[2]),main="PCA: top variable VST genes")
      legend("topright",legend=levels(m$condition),col=c("#2563eb","#dc2626"),pch=19,bty="n")
      write.table(data.frame(sample_id=rownames(pcs$x),condition=m$condition,
                             PC1=pcs$x[,1],PC2=pcs$x[,2]),"/work/pca_scores.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    })
    diagnostic("heatmap.png", function() {
      selected <- transformed[head(eligible,30),,drop=FALSE]
      heatmap(selected,scale="row",ColSideColors=c("#2563eb","#dc2626")[as.integer(m$condition)],
              col=colorRampPalette(c("#2563eb","white","#dc2626"))(101),
              margins=c(9,7),main="Top variable VST genes (row-scaled)")
    })
  } else {
    cat("Insufficient variable VST genes for PCA/heatmap.\n",file="/work/diagnostic_warnings.txt",append=TRUE)
  }
}

'''
REPORT = r'''
r <- read.delim("/previous/analysis/deseq2_results.tsv", check.names=FALSE,quote="",comment.char="")
ok <- is.finite(r$log2FoldChange) & is.finite(r$padj) & r$padj>=0 & r$padj<=1
if (!any(ok)) stop("No finite adjusted p-values for report")
x <- r$log2FoldChange[ok]; y <- -log10(pmax(r$padj[ok],.Machine$double.xmin))
png("/work/volcano.png", width=1000,height=800,res=120)
plot(x,y,pch=16,cex=.55,col=ifelse(r$padj[ok]<.05,"#b91c1c","#64748b"),
     xlab="log2 fold change",ylab="-log10 adjusted p-value",main="DESeq2 differential expression")
abline(h=-log10(.05),lty=2)
dev.off()
writeLines(c(readLines("/previous/analysis/methods.txt"),
 paste("Genes in result:",nrow(r)),paste("Finite adjusted p-values:",sum(ok)),
 paste("Adjusted p < 0.05:",sum(r$padj[ok]<.05)),
 "Volcano plot excludes undefined adjusted p-values; zero values clipped for display only."),
 "/work/report.txt")
'''
