"""QC gate: checks whether a differential-analysis result is safe to report.
Thresholds are heuristics, not calibrated."""
import numpy as np, pandas as pd
from scipy import stats

T = dict(lam_warn=1.5, lam_mild=1.2, lam_low=0.9, n_warn=5, n_fail=3,
         assoc_p=0.05, assoc_v=0.3, pc_cov=0.3, pc_group=0.5, n_pcs=5, n_feat=5000)

def lambda_gc(p):
    p = np.asarray(p, float); p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    return float(np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1))

def _numeric(x):
    x = np.asarray(x); return np.issubdtype(x.dtype, np.number) and len(np.unique(x)) > 6

def adj_r2(y, x):
    y = np.asarray(y, float); x = np.asarray(x); n = len(y)
    sst = ((y - y.mean()) ** 2).sum()
    if sst == 0: return 0.0
    if _numeric(x): r2, k = np.corrcoef(y, x.astype(float))[0, 1] ** 2, 2
    else:
        lv = np.unique(x); k = len(lv)
        r2 = sum((x == l).sum() * (y[x == l].mean() - y.mean()) ** 2 for l in lv) / sst
    return float(max(0.0, 1 - (1 - r2) * (n - 1) / (n - k))) if n > k else 0.0

def _chi(ct):
    e = ct.sum(1, keepdims=True) * ct.sum(0, keepdims=True) / ct.sum()
    return float(((ct - e) ** 2 / e).sum())

def assoc_perm(g, c, n_perm=2000, seed=0):
    g, c = np.asarray(g), np.asarray(c)
    ct = pd.crosstab(g, c).values; obs = _chi(ct); rng = np.random.default_rng(seed)
    hits = sum(_chi(pd.crosstab(rng.permutation(g), c).values) >= obs - 1e-9 for _ in range(n_perm))
    return (obs / (ct.sum() * (min(ct.shape) - 1))) ** 0.5, (hits + 1) / (n_perm + 1)

def run_gate(name, matrix, sheet, id_col, group_col, groups, p_values, covariates=(), paired_by=None):
    flags = []
    flag = lambda lvl, chk, msg: flags.append(dict(level=lvl, check=chk, message=msg))
    s = sheet[sheet[group_col].isin(groups)].reset_index(drop=True)

    if paired_by:
        n_by = {g: int(s.loc[s[group_col] == g, paired_by].nunique()) for g in groups}
        if not s.groupby(paired_by)[group_col].nunique().eq(len(groups)).all():
            flag("WARN", "pairing", "some subjects are missing one of the paired groups")
    else:
        n_by = {g: int((s[group_col] == g).sum()) for g in groups}
    m = min(n_by.values())
    if m < T["n_fail"]: flag("FAIL", "sample_size", f"smallest group has n={m}")
    elif m < T["n_warn"]: flag("WARN", "sample_size", f"smallest group has n={m}; low power")

    for c in covariates:
        col = s[c].values
        if _numeric(col):
            a, b = [col[s[group_col] == g].astype(float) for g in groups[:2]]
            pv = stats.mannwhitneyu(a, b).pvalue
            if pv < T["assoc_p"]: flag("WARN", "imbalance", f"{c} differs between groups (Mann-Whitney p={pv:.3g}); model it")
            continue
        ct = pd.crosstab(s[group_col], col)
        if ct.shape[0] < 2 or ct.shape[1] < 2: continue
        if ((ct > 0).sum(axis=0) == 1).all():
            flag("FAIL", "perfect_confound", f"every {c} level contains only one group; no adjustment can separate group from {c}")
            continue
        v, p = assoc_perm(s[group_col], col)
        if p < T["assoc_p"] and v >= T["assoc_v"]:
            flag("WARN", "imbalance", f"{c} is unevenly spread across groups (V={v:.2f}, perm p={p:.3f})")

    X = matrix[s[id_col].tolist()].dropna()
    top = X.var(axis=1).nlargest(T["n_feat"]).index
    Zdf = X.loc[top].T
    if paired_by:   # remove between-person differences so PCs show the within-pair change
        Zdf = Zdf - Zdf.groupby(s[paired_by].values).transform("mean")
    Z = Zdf.values; Z = Z - Z.mean(0)
    u, sv, _ = np.linalg.svd(Z, full_matrices=False)
    pcs, ve = u * sv, sv ** 2 / (sv ** 2).sum()
    rows = []
    for i in range(min(T["n_pcs"], pcs.shape[1])):
        r = {"PC": i + 1, "var%": round(100 * ve[i], 1), "group": round(adj_r2(pcs[:, i], s[group_col]), 2)}
        for c in covariates: r[c] = round(adj_r2(pcs[:, i], s[c]), 2)
        rows.append(r)
    for r in rows[:3]:
        for c in covariates:
            if r[c] >= T["pc_cov"] and r[c] >= r["group"]:
                flag("WARN", "pc_covariate", f"PC{r['PC']} ({r['var%']}% var) tracks {c} (adj R2={r[c]}) at least as much as group ({r['group']})")
    if rows and rows[0]["group"] >= T["pc_group"]:
        flag("INFO", "pc_group", f"PC1 is dominated by group (adj R2={rows[0]['group']}): a strong effect, or a group-linked difference not in the metadata")

    lam = lambda_gc(p_values)
    structural = any(f["check"] in ("perfect_confound", "imbalance", "sample_size", "pairing") for f in flags)
    drivers = [c for c in covariates if any(f["check"] == "pc_covariate" and f" tracks {c} " in f["message"] for f in flags)]
    if lam > T["lam_warn"]:
        if structural:
            flag("FAIL", "lambda", f"lambda={lam:.2f} and the design has a structural problem (see above). Do not report hit counts.")
        elif drivers:
            flag("WARN", "lambda", f"lambda={lam:.2f}; {', '.join(drivers)} drives major variation. Refit with it and compare lambda "
                 "before reporting hits (only adjust for technical variables, not something the treatment itself changes).")
        else:
            flag("WARN", "lambda", f"lambda={lam:.2f}; no measured covariate explains it. Could be a real broad effect or an unmeasured "
                 "confound. Do not report hit counts as findings until explained.")
    elif lam > T["lam_mild"]: flag("INFO", "lambda", f"lambda={lam:.2f}: mild inflation")
    elif lam < T["lam_low"]: flag("INFO", "lambda", f"lambda={lam:.2f}: deflated (low power or over-adjustment)")

    lv = {f["level"] for f in flags}
    return dict(name=name, groups=groups, n=n_by, lambda_gc=round(lam, 2), pcs=rows, flags=flags,
                verdict="FAIL" if "FAIL" in lv else "WARN" if "WARN" in lv else "PASS")

def print_report(r):
    print(f"\n=== {r['name']}  {r['groups']}  n={r['n']}  ->  {r['verdict']} ===")
    print(pd.DataFrame(r["pcs"]).to_string(index=False))
    for f in r["flags"]: print(f"[{f['level']}] {f['check']}: {f['message']}")
    if not r["flags"]: print("no flags")
