import rpy2.robjects as ro
from rpy2.robjects import pandas2ri
from rpy2.robjects.packages import importr
import pandas as pd
import numpy as np
import os
import json

# pandas2ri.activate() -- deprecated

def run_r(code: str) -> str:
    try:
        result = ro.r(code)
        return str(result)
    except Exception as e:
        raise Exception(f"R execution error: {str(e)}")

def test_r_connection() -> dict:
    try:
        ro.r('library(minfi)')
        ro.r('library(limma)')
        version = str(ro.r('as.character(packageVersion("minfi"))')[0])
        return {"status": "ok", "minfi_version": version}
    except Exception as e:
        return {"status": "error", "message": str(e)}

def capture_r_output(r_code: str) -> str:
    """Run R code and capture printed output."""
    output = []

    import rpy2.rinterface_lib.callbacks as cb
    old = cb.consolewrite_print
    cb.consolewrite_print = lambda x: output.append(x)

    try:
        ro.r(r_code)
    finally:
        cb.consolewrite_print = old

    return "".join(output)

def run_methylation_qc(idat_dir: str, output_dir: str) -> dict:
    os.makedirs(output_dir, exist_ok=True)

    r_code = f"""
    library(minfi)
    library(jsonlite)

    cat("Loading IDAT files...\\n")

    # read directly from directory — no sample sheet needed
    rgSet <- read.metharray.exp("{idat_dir}", force=TRUE, recursive=TRUE)

    cat("Samples loaded:", ncol(rgSet), "\\n")
    cat("Probes:", nrow(rgSet), "\\n")

    # detection P values
    detP <- detectionP(rgSet)

    # QC metrics
    qc <- getQC(preprocessRaw(rgSet))

    # flag failed samples
    failed <- colMeans(detP > 0.05) > 0.01
    cat("Failed samples:", sum(failed), "\\n")

    # save QC plot
    png("{output_dir}/qc_plot.png", width=800, height=600)
    plotQC(qc)
    dev.off()

    # detection P histogram
    png("{output_dir}/detection_p.png", width=800, height=600)
    hist(rowMeans(detP), main="Mean Detection P-values per probe",
         xlab="Mean Detection P", col="steelblue", breaks=50)
    dev.off()

    metrics <- list(
        n_samples = ncol(rgSet),
        n_probes = nrow(rgSet),
        n_failed_samples = as.integer(sum(failed)),
        failed_sample_names = colnames(rgSet)[failed],
        mean_detection_p = round(mean(detP), 6),
        median_meth_signal = round(median(qc$mMed), 2),
        median_unmeth_signal = round(median(qc$uMed), 2)
    )

    cat("QC_METRICS_JSON:", toJSON(metrics, auto_unbox=TRUE), "\\n")
    """

    try:
        full_output = capture_r_output(r_code)

        for line in full_output.split("\n"):
            if "QC_METRICS_JSON:" in line:
                metrics_json = line.split("QC_METRICS_JSON:")[1].strip()
                metrics = json.loads(metrics_json)
                metrics["qc_plot"] = f"{output_dir}/qc_plot.png"
                metrics["detection_p_plot"] = f"{output_dir}/detection_p.png"
                metrics["status"] = "success"
                return metrics

        return {
            "status": "error",
            "message": "QC metrics not found in output",
            "output": full_output[-2000:]
        }

    except Exception as e:
        return {"status": "error", "message": str(e)}


def run_methylation_normalization(idat_dir: str, output_dir: str) -> dict:
    os.makedirs(output_dir, exist_ok=True)
    beta_path = f"{output_dir}/beta_matrix.csv"

    r_code = f"""
    library(minfi)

    cat("Loading IDAT files...\\n")
    rgSet <- read.metharray.exp("{idat_dir}", force=TRUE, recursive=TRUE)
    cat("Loaded:", ncol(rgSet), "samples\\n")

    # detection P filter
    detP <- detectionP(rgSet)
    keep_probes <- rowMeans(detP < 0.01) == 1
    cat("Probes passing QC:", sum(keep_probes), "of", nrow(detP), "\\n")

    # normalize
    cat("Running preprocessFunnorm...\\n")
    grSet <- preprocessFunnorm(rgSet)
    grSet <- grSet[keep_probes,]

    # beta values
    beta <- getBeta(grSet)
    cat("Beta matrix:", nrow(beta), "x", ncol(beta), "\\n")

    write.csv(beta, "{beta_path}", row.names=TRUE)
    cat("NORM_COMPLETE:TRUE\\n")
    """

    try:
        full_output = capture_r_output(r_code)

        if "NORM_COMPLETE:TRUE" in full_output:
            return {
                "status": "success",
                "beta_matrix_path": beta_path,
                "log": full_output[-1000:]
            }
        else:
            return {
                "status": "error",
                "message": "Normalization did not complete",
                "log": full_output[-2000:]
            }

    except Exception as e:
        return {"status": "error", "message": str(e)}
