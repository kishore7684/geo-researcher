suppressMessages({library(minfi); library(jsonlite)})
args <- commandArgs(TRUE)
a <- as.list(setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args)))
get <- function(k, def) if (!is.null(a[[k]]) && nzchar(a[[k]])) a[[k]] else def
dir <- path.expand(a$dir); wd <- a$wd
detp <- as.numeric(get("detp", "0.05")); maxfail <- as.numeric(get("max_failed_frac", "0.01"))
sex_col <- get("sex_col", "")
ss <- read.csv(file.path(dir, "sample_sheet.csv"), stringsAsFactors=FALSE, check.names=FALSE)
if (anyNA(ss$basename)) stop("samples without IDAT files: ", paste(ss$gsm[is.na(ss$basename)], collapse=", "))
targets <- data.frame(Sample_Name=ss$gsm, Basename=file.path(dir, "idat", ss$basename), stringsAsFactors=FALSE)
miss <- !file.exists(paste0(targets$Basename, "_Grn.idat")) | !file.exists(paste0(targets$Basename, "_Red.idat"))
if (any(miss)) stop("missing IDAT files for: ", paste(ss$gsm[miss], collapse=", "))
rg <- read.metharray.exp(targets=targets, force=TRUE)
colnames(rg) <- ss$gsm
dir.create(file.path(dir, "derived"), showWarnings=FALSE)
saveRDS(rg, file.path(dir, "derived", "rgSet.rds"))
dp <- detectionP(rg)
ff <- colMeans(dp > detp); failed <- names(ff)[ff > maxfail]
png(file.path(wd, "qc_plot.png"), 800, 600); plotQC(getQC(preprocessRaw(rg))); invisible(dev.off())
png(file.path(wd, "detection_failed_fraction.png"), 900, 500)
barplot(ff, las=2, cex.names=.6, col=ifelse(ff > maxfail, "red", "steelblue"),
        ylab=paste0("fraction of probes with detP > ", detp)); abline(h=maxfail, lty=2); invisible(dev.off())
mism <- character(0); checked <- FALSE
if (nzchar(sex_col) && sex_col %in% names(ss)) {
  pred <- as.character(getSex(mapToGenome(preprocessRaw(rg)))$predictedSex)
  rec <- toupper(substr(ss[[sex_col]], 1, 1)); checked <- TRUE
  mism <- ss$gsm[!is.na(pred) & rec %in% c("M", "F") & pred != rec]
}
out <- list(n_samples=ncol(rg), n_probes=nrow(rg), mean_detp=signif(mean(dp), 3), max_failed_frac=maxfail,
            failed_samples=as.list(failed), sex_checked=checked, sex_mismatch=as.list(mism))
writeLines(toJSON(out, auto_unbox=TRUE, pretty=TRUE), file.path(wd, "qc_summary.json"))
