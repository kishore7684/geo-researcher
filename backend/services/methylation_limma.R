suppressPackageStartupMessages(library(limma))
options(digits=15)
meta <- read.delim("/previous/preprocess/sample_metadata.tsv",colClasses="character",check.names=FALSE,quote="",comment.char="",na.strings=NULL)
contrast <- read.delim("/inputs/contrast.tsv",colClasses="character",check.names=FALSE,quote="",comment.char="",na.strings=NULL)
ctrl <- contrast$control[1]; trt <- contrast$treatment[1]
beta <- as.matrix(read.delim(gzfile("/previous/preprocess/beta.tsv.gz"),row.names=1,colClasses=c("character",rep("numeric",nrow(meta))),check.names=FALSE,quote="",comment.char="",na.strings=NULL))
stopifnot(is.numeric(beta),all(is.finite(beta)),all(beta>=0 & beta<=1),identical(colnames(beta),meta$sample_id),
 !anyDuplicated(meta$biological_unit),all(meta$condition %in% c(ctrl,trt)),sum(meta$condition==ctrl)>=3,sum(meta$condition==trt)>=3)
m <- log2(pmin(pmax(beta,1e-6),1-1e-6)/(1-pmin(pmax(beta,1e-6),1-1e-6)))
group <- factor(ifelse(meta$condition==trt,"treatment","control"),levels=c("control","treatment"))
design <- model.matrix(~group)
fit <- lmFit(m,design)
stopifnot(any(is.finite(fit$sigma)&fit$sigma>0))
fit <- eBayes(fit)
tt <- topTable(fit,coef=2,number=Inf,sort.by="none",adjust.method="BH")
stopifnot(identical(rownames(tt),rownames(beta)),all(is.finite(tt$P.Value)),all(is.finite(tt$adj.P.Val)))
bc <- rowMeans(beta[,group=="control",drop=FALSE]);bt <- rowMeans(beta[,group=="treatment",drop=FALSE])
res <- data.frame(probe_id=rownames(beta),mean_beta_control=bc,mean_beta_treatment=bt,delta_beta=bt-bc,
 delta_M=tt$logFC,moderated_t=tt$t,p_value=tt$P.Value,p_adjusted=tt$adj.P.Val,check.names=FALSE)
res <- res[order(res$p_adjusted,-abs(res$delta_beta)),]
con <- gzfile("/work/differential_methylation.tsv.gz","wt")
write.table(res,con,sep="\t",quote=FALSE,row.names=FALSE);close(con)
writeLines(c("Research use only. Processed beta matrix; no raw IDAT processing.",
 paste("Contrast:",trt,"vs",ctrl),"Unpaired two-group limma lmFit/eBayes on log2(clipped beta/(1-clipped beta)); epsilon 1e-6; BH.",
 "Delta beta is arithmetic difference of original input beta means, not inverse transform of fitted delta M.",
 paste("Selected samples:",ncol(beta)),paste("Tested probes:",nrow(beta)),
 "Independent biological units, normalization and upstream array QC are researcher assertions. No batch, cell composition, age, sex or other covariates modeled. No DMR or clinical interpretation."),
 "/work/methods.txt")
writeLines(capture.output(sessionInfo()),"/work/session_info.txt")
cols <- ifelse(group=="control","#2563eb","#dc2626")
png("/work/volcano.png",width=1000,height=800,res=120)
plot(res$delta_beta,-log10(pmax(res$p_adjusted,.Machine$double.xmin)),pch=16,cex=.5,
 col=ifelse(res$p_adjusted<.05,"#b91c1c","#94a3b8"),xlab="Delta beta (treatment - control)",ylab="-log10 BH adjusted p",main="Differential methylation (limma M-value test)")
abline(h=-log10(.05),lty=2);abline(v=0,lty=2);dev.off()
vv <- apply(m,1,var);ix <- head(order(vv,decreasing=TRUE),5000)
pc <- prcomp(t(m[ix,,drop=FALSE]),center=TRUE,scale.=FALSE)
expl <- 100*pc$sdev^2/sum(pc$sdev^2)
write.table(data.frame(sample_id=meta$sample_id,condition=meta$condition,PC1=pc$x[,1],PC2=pc$x[,2]),"/work/pca_scores.tsv",sep="\t",quote=FALSE,row.names=FALSE)
png("/work/pca.png",width=1000,height=800,res=120)
plot(pc$x[,1:2,drop=FALSE],pch=19,col=cols,xlab=sprintf("PC1 (%.1f%%)",expl[1]),ylab=sprintf("PC2 (%.1f%%)",expl[2]),main="PCA: top variable M-value probes")
legend("topright",legend=c(ctrl,trt),col=c("#2563eb","#dc2626"),pch=19,bty="n");dev.off()
png("/work/heatmap.png",width=1200,height=900,res=120)
sel <- beta[head(res$probe_id,30),,drop=FALSE]
heatmap(sel,scale="none",col=colorRampPalette(c("#2166ac","white","#b2182b"))(101),
 breaks=seq(0,1,length.out=102),ColSideColors=cols,margins=c(9,9),main="Top ranked probes: original beta values")
dev.off()
