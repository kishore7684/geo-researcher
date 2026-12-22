import os, pandas as pd
from backend.services.qc_gate import run_gate, print_report
d = os.path.expanduser("~/geo_data/GSE98876")
beta = pd.read_csv(f"{d}/normalized/beta_matrix.csv", index_col=0)
ss = pd.read_csv(f"{d}/sample_sheet.csv")
ss["chip"] = ss["basename"].str.split("_").str[1]
ss["global_mean"] = beta[ss["basename"]].mean().values
for name, groups, f, paired, covs in [
    ("T1_vs_T2_paired", ["patient_t1", "patient_t2"], "dmp_T1_vs_T2_paired.csv", "patient", ["chip", "global_mean"]),
    ("T1_vs_control",   ["patient_t1", "control"],    "dmp_T1_vs_control.csv",   None,      ["chip", "age", "global_mean"])]:
    p = pd.read_csv(f"{d}/{f}")["P.Value"]
    print_report(run_gate(name, beta, ss, "basename", "group", groups, p, covs, paired))
