import rpy2.robjects as ro
import os
import json

def capture_r_output(r_code: str) -> str:
    output = []
    import rpy2.rinterface_lib.callbacks as cb
    old = cb.consolewrite_print
    cb.consolewrite_print = lambda x: output.append(x)
    try:
        ro.r(r_code)
    finally:
        cb.consolewrite_print = old
    return "".join(output)

def run_differential_methylation(
    beta_matrix_path: str,
    sample_metadata: dict,
    output_dir: str
) -> dict:
    """
    Run limma differential methylation analysis.
    sample_metadata: {sample_name: group_label}
    """
    os.makedirs(output_dir, exist_ok=True)

    # build R vectors from metadata
    sample_names = list(sample_metadata.keys())
    group_labels = list(sample_metadata.values())

    samples_r = '", "'.join(sample_names)
    groups_r = '", "'.join(group_labels)

    dmp_path = f"{output_dir}/DMPs.csv"
    volcano_path = f"{output_dir}/volcano_plot.png"
    heatmap_path = f"{output_dir}/heatmap_top50.png"

    r_code = f"""
    library(limma)
    library(minfi)
    library(pheatmap)

    cat("Loading beta matrix...\\n")
    beta <- as.matrix(read.csv("{beta_matrix_path}", row.names=1))
    cat("Beta matrix:", nrow(beta), "probes x", ncol(beta), "samples\\n")

    # sample groups
    samples <- c("{samples_r}")
    groups <- c("{groups_r}")

    # subset to available samples
    available <- intersect(samples, colnames(beta))
    cat("Samples available:", length(available), "of", length(samples), "\\n")

    if (length(available) < 4) {{
        cat("ERROR: Not enough samples for differential analysis\\n")
        stop("Need at least 4 samples")
    }}

    beta_sub <- beta[, available]
    groups_sub <- groups[match(available, samples)]
    groups_sub <- factor(groups_sub)

    cat("Groups:\\n")
    print(table(groups_sub))

    # convert to M-values for limma
    mvals <- log2(beta_sub / (1 - beta_sub))
    mvals[!is.finite(mvals)] <- NA
    mvals <- mvals[complete.cases(mvals),]
    cat("M-values matrix:", nrow(mvals), "probes\\n")

    # limma design
    design <- model.matrix(~0 + groups_sub)
    colnames(design) <- levels(groups_sub)

    fit <- lmFit(mvals, design)

    # contrast: first vs second group
    lvls <- levels(groups_sub)
    contrast_str <- paste0(lvls[1], "-", lvls[2])
    contrast <- makeContrasts(contrasts=contrast_str, levels=design)
    fit2 <- contrasts.fit(fit, contrast)
    fit2 <- eBayes(fit2)

    # results
    results <- topTable(fit2, number=Inf, sort.by="p")
    results$probe <- rownames(results)
    cat("Total probes tested:", nrow(results), "\\n")

    sig <- results[results$adj.P.Val < 0.05,]
    cat("Significant DMPs (FDR<0.05):", nrow(sig), "\\n")

    hyper <- sig[sig$logFC > 0,]
    hypo  <- sig[sig$logFC < 0,]
    cat("Hypermethylated:", nrow(hyper), "\\n")
    cat("Hypomethylated:", nrow(hypo), "\\n")

    # save DMPs
    write.csv(results[results$adj.P.Val < 0.05,], "{dmp_path}", row.names=FALSE)

    # volcano plot
    png("{volcano_path}", width=900, height=700)
    plot(results$logFC, -log10(results$P.Value),
         pch=20, cex=0.3,
         col=ifelse(results$adj.P.Val < 0.05 & abs(results$logFC) > 1,
                    ifelse(results$logFC > 0, "red", "blue"), "grey"),
         xlab="Log2 Fold Change (M-value)",
         ylab="-log10(P-value)",
         main=paste("Volcano Plot:", contrast_str))
    abline(h=-log10(0.05), lty=2, col="darkgreen")
    abline(v=c(-1,1), lty=2, col="orange")
    legend("topright", c("Hyper","Hypo","NS"),
           col=c("red","blue","grey"), pch=20)
    dev.off()

    # heatmap top 50
    top50 <- head(results[order(results$adj.P.Val),], 50)
    beta_top50 <- beta_sub[rownames(top50),]

    png("{heatmap_path}", width=1000, height=1200)
    pheatmap(beta_top50,
             annotation_col=data.frame(Group=groups_sub,
                                       row.names=colnames(beta_sub)),
             show_rownames=FALSE,
             main="Top 50 DMPs - Beta Values",
             color=colorRampPalette(c("blue","white","red"))(100))
    dev.off()

    metrics <- list(
        total_probes_tested = nrow(results),
        n_significant_dmps = nrow(sig),
        n_hypermethylated = nrow(hyper),
        n_hypomethylated = nrow(hypo),
        top_dmp = results$probe[1],
        top_dmp_logFC = round(results$logFC[1], 4),
        top_dmp_fdr = round(results$adj.P.Val[1], 6),
        contrast = contrast_str
    )

    library(jsonlite)
    cat("DMP_METRICS_JSON:", toJSON(metrics, auto_unbox=TRUE), "\\n")
    """

    try:
        full_output = capture_r_output(r_code)

        for line in full_output.split("\n"):
            if "DMP_METRICS_JSON:" in line:
                metrics_json = line.split("DMP_METRICS_JSON:")[1].strip()
                metrics = json.loads(metrics_json)
                metrics["dmp_table_path"] = dmp_path
                metrics["volcano_plot"] = volcano_path
                metrics["heatmap_path"] = heatmap_path
                metrics["status"] = "success"
                return metrics

        return {
            "status": "error",
            "message": "DMP metrics not found",
            "log": full_output[-3000:]
        }

    except Exception as e:
        return {"status": "error", "message": str(e)}
