suppressMessages({library(minfi); library(jsonlite)})
args <- commandArgs(TRUE)
a <- as.list(setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args)))
get <- function(k, def) if (!is.null(a[[k]]) && nzchar(a[[k]])) a[[k]] else def
dir <- path.expand(a$dir); wd <- a$wd
method <- get("method", "funnorm"); detp <- as.numeric(get("detp_probe", "0.01"))
rm_snps <- as.logical(get("remove_snps", "TRUE")); rm_xy <- as.logical(get("remove_xy", "TRUE"))
rg <- readRDS(file.path(dir, "derived", "rgSet.rds")); dp <- detectionP(rg)
gr <- switch(method,
  funnorm  = preprocessFunnorm(rg),
  quantile = preprocessQuantile(rg),
  noob     = ratioConvert(mapToGenome(preprocessNoob(rg))),
  raw      = ratioConvert(mapToGenome(preprocessRaw(rg))),
  stop("unknown method: ", method))
n0 <- nrow(gr)
gr <- gr[rownames(gr) %in% rownames(dp)[rowSums(dp >= detp) == 0], ]; n1 <- nrow(gr)
if (rm_snps) gr <- dropLociWithSnps(gr)
n2 <- nrow(gr)
if (rm_xy) { ann <- getAnnotation(gr); gr <- gr[!(ann$chr %in% c("chrX", "chrY")), ] }
n3 <- nrow(gr)
beta <- getBeta(gr)
write.csv(beta, file.path(dir, "derived", "beta_matrix.csv"))
png(file.path(wd, "beta_density.png"), 800, 500); densityPlot(beta, main="beta values after normalization"); invisible(dev.off())
out <- list(method=method, n_samples=ncol(beta), probes_start=n0, after_detp=n1, after_snps=n2,
            after_xy=n3, frac_kept=round(n3 / n0, 3))
writeLines(toJSON(out, auto_unbox=TRUE, pretty=TRUE), file.path(wd, "normalize_summary.json"))
