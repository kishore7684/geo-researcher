suppressMessages({library(affy); library(limma); library(hgu133a2.db); library(jsonlite)})
d <- commandArgs(trailingOnly=TRUE)[1]
ss <- read.csv(file.path(d,"sample_sheet.csv"), stringsAsFactors=FALSE)
files <- list.files(file.path(d,"cel"), pattern="\\.cel(\\.gz)?$", ignore.case=TRUE, full.names=TRUE)
gsm_of <- sub("[._].*","", basename(files))
files <- files[match(ss$gsm, gsm_of)]
if (any(is.na(files))) stop(paste("No CEL file for:", paste(ss$gsm[is.na(files)], collapse=", ")))

afb <- ReadAffy(filenames=files, sampleNames=ss$gsm)
cat("CDF:", cdfName(afb), "\n")               # expect HG-U133A_2
eset <- rma(afb)
E <- exprs(eset)

ss$group <- factor(make.names(ss$group))
cat("Groups:\n"); print(table(ss$group))

# QC plots
png(file.path(d,"qc_boxplot.png"), 1000, 500); par(mfrow=c(1,2))
boxplot(log2(exprs(afb)+1), main="Raw (log2)", las=2, cex.axis=.5)
boxplot(E, main="RMA normalized", las=2, cex.axis=.5); dev.off()
pc <- prcomp(t(E), scale.=TRUE); ve <- round(100*pc$sdev^2/sum(pc$sdev^2),1)
png(file.path(d,"pca.png"), 700, 600)
plot(pc$x[,1], pc$x[,2], col=as.integer(ss$group), pch=19, cex=1.5,
     xlab=paste0("PC1 (",ve[1],"%)"), ylab=paste0("PC2 (",ve[2],"%)"))
legend("topright", levels(ss$group), col=1:nlevels(ss$group), pch=19); dev.off()

# filter weakly expressed probes
keep <- rowSums(E > 5) >= 6
E <- E[keep,]; cat("Probes kept:", nrow(E), "of", length(keep), "\n")

design <- model.matrix(~0 + ss$group); colnames(design) <- levels(ss$group)
fit <- lmFit(E, design)
cn <- c("Ectopic-Normal","Ectopic-Eutopic","Eutopic-Normal")
cn <- cn[sapply(strsplit(cn,"-"), function(x) all(x %in% levels(ss$group)))]
fit2 <- eBayes(contrasts.fit(fit, makeContrasts(contrasts=cn, levels=design)))

res <- list()
for (c in cn) {
  tt <- topTable(fit2, coef=c, number=Inf, sort.by="P")
  tt$probe <- rownames(tt)
  tt$symbol <- mapIds(hgu133a2.db, tt$probe, "SYMBOL", "PROBEID", multiVals="first")
  write.csv(tt, file.path(d, paste0("DEG_", c, ".csv")), row.names=FALSE)
  res[[c]] <- list(fdr05=sum(tt$adj.P.Val<0.05),
                   fdr05_lfc1=sum(tt$adj.P.Val<0.05 & abs(tt$logFC)>1),
                   p001=sum(tt$P.Value<0.001),
                   top=tt$symbol[1:5],
                   lambda=round(median(qchisq(1-tt$P.Value,1))/qchisq(0.5,1),2))
}
writeLines(toJSON(res, auto_unbox=TRUE, pretty=TRUE), file.path(d,"deg_summary.json"))
cat(toJSON(res, auto_unbox=TRUE, pretty=TRUE))
