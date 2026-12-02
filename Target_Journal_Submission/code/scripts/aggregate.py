"""Aggregate per-job outputs into machine-readable result files and run the pre-specified statistics.

Writes: results/raw_results.csv, results/timings.csv, results/metrics.json, results/statistics.json,
        results/statistics_table.csv
"""
from __future__ import annotations

import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from kincp.statistics.tests import holm, paired_compare  # noqa: E402
from kincp.utils import RESULTS_DIR, dump_json, regime_display  # noqa: E402

JOBS = RESULTS_DIR / "jobs"
COMPETITORS = ["Gauss-PEV", "Bayes-GBLUP", "Gauss-homosc", "SCP", "NormCP", "CV+", "CalPred-style",
               "CalPred-style(rand)", "KinCP-LCP"]
ABLATIONS = ["KinCP-A", "KinCP-B", "KinCP-C", "KinCP-AB", "KinCP-AC", "KinCP-BC", "KinCP-ABC"]
ENDPOINTS = [("cond_err", True), ("cov_dev", True), ("iscore", True)]


def load(mode: str = "full"):
    """Load only the jobs that belong to the requested mode's job list (prevents quick-mode duplicates)."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
    from run_experiments import job_id, job_specs
    ids = [job_id(sp) for sp in job_specs(mode)]
    have = [i for i in ids if (JOBS / f"{i}__summary.csv").exists()]
    missing = sorted(set(ids) - set(have))
    s = pd.concat([pd.read_csv(JOBS / f"{i}__summary.csv") for i in have], ignore_index=True)
    t = pd.concat([pd.read_csv(JOBS / f"{i}__timing.csv") for i in have], ignore_index=True)
    s["job_id"] = np.repeat(have, [len(pd.read_csv(JOBS / f"{i}__summary.csv")) for i in have])
    s["regime"] = s["regime"].map(regime_display)
    t["regime"] = t["regime"].map(regime_display)
    return s, t, missing


def null_floor(n_unique: int, target: float = 0.90, n_bins: int = 5, n_sim: int = 20000, seed: int = 7):
    """Expected conditional coverage error and worst-quintile coverage of a *perfectly calibrated* method,
    due only to binomial sampling of n_unique/5 individuals per quintile (noise floor)."""
    rng = np.random.default_rng(seed)
    m = max(int(n_unique // n_bins), 1)
    c = rng.binomial(m, target, size=(n_sim, n_bins)) / m
    return float(np.abs(c - target).mean()), float(c.min(axis=1).mean())


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    s, t, missing = load(mode)
    dump_json(dict(mode=mode, n_jobs_loaded=int(s["job_id"].nunique()), missing_jobs=missing),
              RESULTS_DIR / "aggregation_manifest.json")
    import json as _json
    audit = {r["dataset"]: r for r in _json.load(open(RESULTS_DIR / "data_audit.json"))}
    floors = {}
    for (ds, tr) in s[["dataset", "trait"]].drop_duplicates().itertuples(index=False):
        n_u = audit[ds]["traits"][tr]["n"] if tr in audit[ds]["traits"] else audit[ds]["n"]
        floors[(ds, tr)] = null_floor(n_u)
    s["null_cond_err"] = [floors[(d, t)][0] for d, t in zip(s.dataset, s.trait)]
    s["null_worst_bin_cov"] = [floors[(d, t)][1] for d, t in zip(s.dataset, s.trait)]
    s.to_csv(RESULTS_DIR / "raw_results.csv", index=False)
    t.to_csv(RESULTS_DIR / "timings.csv", index=False)
    real = s[(s["tag"] == "main")]
    units = ["dataset", "trait"]
    stats_rows = []
    for base in ["GBLUP", "RKHS", "LightGBM"]:
        for reg in ["R1", "R2", "R3", "R2k5"]:
            sub = real[(real.base == base) & (real.regime == reg) & (real.alpha == 0.10)]
            if sub.empty:
                continue
            for ep, lib in ENDPOINTS:
                comp = paired_compare(sub, units, "method", "KinCP", COMPETITORS + ABLATIONS, ep, lib)
                comp["base"], comp["regime"] = base, reg
                stats_rows.append(comp)
    st = pd.concat(stats_rows, ignore_index=True)
    # Holm correction within each (base, endpoint) family, separately for baselines and ablations
    st["family"] = np.where(st["competitor"].isin(ABLATIONS), "ablation", "baseline")
    st["p_holm"] = np.nan
    st["regset"] = np.where(st["regime"].isin(["R1", "R2"]), "main", "supp")
    for _, g in st.groupby(["base", "endpoint", "family", "regset"]):
        ok = g["p_value"].notna()
        st.loc[g.index[ok], "p_holm"] = holm(g.loc[ok, "p_value"].to_numpy())
    st.to_csv(RESULTS_DIR / "statistics_table.csv", index=False)
    # Reviewer 1, M2: species as the unit (traits averaged within species), GBLUP, baseline family
    sp_rows = []
    for reg in ["R1", "R2"]:
        sub = real[(real.base == "GBLUP") & (real.regime == reg) & (real.alpha == 0.10)]
        sub = sub.groupby(["dataset", "method"], as_index=False)[["cond_err", "cov_dev", "iscore"]].mean()
        for ep, lib in ENDPOINTS:
            comp = paired_compare(sub, ["dataset"], "method", "KinCP", COMPETITORS, ep, lib)
            comp["regime"] = reg
            sp_rows.append(comp)
    sp = pd.concat(sp_rows, ignore_index=True)
    sp["p_holm"] = np.nan
    for _, g in sp.groupby("endpoint"):
        ok = g["p_value"].notna()
        sp.loc[g.index[ok], "p_holm"] = holm(g.loc[ok, "p_value"].to_numpy())
    sp.to_csv(RESULTS_DIR / "statistics_species.csv", index=False)
    dump_json(dict(
        test="two-sided Wilcoxon signed-rank (zero_method='wilcox'), paired by dataset x trait",
        rationale="units are heterogeneous dataset-trait combinations; endpoint differences are not assumed normal",
        assumptions="independence across units (traits of one dataset share genotypes - see limitations); symmetric differences",
        multiplicity="Holm within (base predictor, endpoint, family) where family = baselines or ablations",
        effect_size="median paired difference (competitor - KinCP; positive favours KinCP for lower-is-better endpoints) with 95% bootstrap CI (10,000 resamples) and matched-pairs rank-biserial correlation",
        rows=st.to_dict(orient="records")), RESULTS_DIR / "statistics.json")
    # metrics.json: median over units of each endpoint per base/regime/method at alpha = 0.10
    m = (real[real.alpha == 0.10].groupby(["base", "regime", "method"])
         [["coverage", "cov_dev", "cond_err", "worst_bin_cov", "width", "iscore", "frac_inf"]].median())
    dump_json({f"{b}|{r}|{meth}": row.to_dict() for (b, r, meth), row in m.iterrows()}, RESULTS_DIR / "metrics.json")
    print("summaries:", len(s), "jobs:", s.groupby(["base", "regime", "tag"]).size().to_dict())


if __name__ == "__main__":
    main()
