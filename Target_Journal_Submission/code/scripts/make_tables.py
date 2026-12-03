"""Generate all manuscript tables from machine-readable results (CSV + Markdown in tables/)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from kincp.data.easygese import COMMON, SPECIES  # noqa: E402
from kincp.utils import RESULTS_DIR, TAB_DIR  # noqa: E402

BASELINES = ["Gauss-PEV", "Bayes-GBLUP", "Gauss-homosc", "SCP", "NormCP", "CV+", "KinCP-ABC", "CalPred-style(rand)",
             "CalPred-style", "KinCP", "KinCP-LCP"]
MNAME = {"Bayes-GBLUP": "Bayesian GBLUP", "KinCP-ABC": "OOF-quantile", "CalPred-style(rand)": "CalPred-style, random pool",
         "CalPred-style": "CalPred-style, pool A", "KinCP-LCP": "KinCP-LCP (calibrated level)",
         "KinCP-LCP(fixed-h)": "KinCP-LCP, fixed bandwidth", "KinCP-RLCP": "KinCP-RLCP (randomized)"}
ABL = ["KinCP", "KinCP-A", "KinCP-B", "KinCP-C", "KinCP-AB", "KinCP-AC", "KinCP-BC", "KinCP-ABC"]
ABL_NAME = {"KinCP": "A+B+C (KinCP)", "KinCP-A": "B+C", "KinCP-B": "A+C", "KinCP-C": "A+B", "KinCP-AB": "C",
            "KinCP-AC": "B", "KinCP-BC": "A", "KinCP-ABC": "none"}


def write(df: pd.DataFrame, name: str, floatfmt=3):
    TAB_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(TAB_DIR / f"{name}.csv", index=False)
    (TAB_DIR / f"{name}.md").write_text(df.to_markdown(index=False, floatfmt=f".{floatfmt}f"))


def mean_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return f"{x.mean():.3f} ± {x.std(ddof=1):.3f}" if len(x) > 1 else (f"{x.mean():.3f}" if len(x) else "NA")


def table1():
    """Main Table 1: datasets, traits and dataset-specific deployment groups (one row per dataset)."""
    from kincp.data.groups import choose_groups
    a = json.load(open(RESULTS_DIR / "data_audit.json"))
    t = pd.read_csv(RESULTS_DIR / "timings.csv")
    t = t[t.alpha.isna() & (t.base == "GBLUP") & (t.tag == "main")]
    rows, rows_s, rows_g = [], [], []
    for r in sorted(a, key=lambda r: COMMON[r["dataset"]]):
        ds = r["dataset"]
        g = choose_groups(ds)
        held = [x for x in g["groups"] if x["group"] in g["held_out_groups"]]
        rows.append({"Species": f"{COMMON[ds]} (*{SPECIES[ds]}*)", "Traits": ", ".join(r["traits_selected"]),
                     "n": r["n"], "Markers": f"{r['summary']['m_polymorphic']:,}",
                     "Near-duplicate pairs": r["near_dup_pairs_gt095"],
                     "Groups k (held out)": f"{g['k']} ({len(held)})",
                     "Held-out group sizes": "/".join(str(x["size"]) for x in held),
                     "G within": np.mean([x["mean_G_within"] for x in held]),
                     "G between": np.mean([x["mean_G_between"] for x in held]),
                     "Max. rel. outside": np.mean([x["mean_max_std_rel_outside"] for x in held])})
        for x in g["groups"]:
            rows_g.append(dict(dataset=COMMON[ds], rule=g["rule"], k=g["k"], held_out=x["group"] in g["held_out_groups"], **x))
        for k_, v in g["silhouette"].items():
            rows_g.append(dict(dataset=COMMON[ds], rule="silhouette curve", k=int(k_), silhouette=v["silhouette"],
                               min_size=v["min_size"], n_usable=v.get("n_usable")))
        for tr in r["traits_selected"]:
            h1 = t[(t.dataset == ds) & (t.trait == tr) & (t.regime == "R1")]
            h2_ = t[(t.dataset == ds) & (t.trait == tr) & (t.regime == "R2")]
            rows_s.append({"Species": COMMON[ds], "Trait": tr, "n phenotyped": r["traits"][tr]["n"],
                           "REML h2 (R1)": h1.h2_reml.mean(), "Bayesian h2 (R1)": h1.h2_bayes.mean(),
                           "GBLUP r (R1)": h1.r_pred.mean(), "GBLUP r (R2)": h2_.r_pred.mean()})
    write(pd.DataFrame(rows), "Table1_datasets_groups")
    write(pd.DataFrame(rows_s), "TableS_traits")
    write(pd.DataFrame(rows_g), "TableS_groups", 4)


def summary_table(s, methods, name, base="GBLUP", namemap=None, regimes=("R1", "R2"), compact=False):
    rows = []
    namemap = namemap if namemap is not None else MNAME
    for reg in regimes:
        g = s[(s.tag == "main") & (s.base == base) & (s.regime == reg) & (s.alpha == 0.10)]
        if g.empty:
            continue
        for m in methods:
            v = g[g.method == m]
            if v.empty:
                continue
            row = {"Regime": reg, "Method": namemap.get(m, m), "Units": len(v),
                   "Coverage": mean_sd(v.coverage), "Abs. cov. deviation": mean_sd(v.cov_dev),
                   "Cond. error": mean_sd(v.cond_err), "Worst-quintile cov.": mean_sd(v.worst_bin_cov),
                   "Width (SD units)": mean_sd(v.width), "Interval score": mean_sd(v.iscore)}
            if compact:
                row.pop("Units")
                row.pop("Abs. cov. deviation")
            rows.append(row)
    write(pd.DataFrame(rows), name)


def table_stats():
    st = pd.read_csv(RESULTS_DIR / "statistics_table.csv")
    st = st[st.base == "GBLUP"]
    st = st[["regime", "endpoint", "family", "competitor", "n_units", "ref_median", "comp_median", "median_diff",
             "ci_low", "ci_high", "rank_biserial", "wins_ref", "wins_comp", "p_value", "p_holm"]]
    st = st.rename(columns={"regime": "Regime", "endpoint": "Endpoint", "family": "Family", "competitor": "Competitor",
                            "n_units": "Units", "ref_median": "KinCP median", "comp_median": "Competitor median",
                            "median_diff": "Median diff.", "ci_low": "CI low", "ci_high": "CI high",
                            "rank_biserial": "Rank-biserial r", "wins_ref": "KinCP better", "wins_comp": "Competitor better",
                            "p_value": "P", "p_holm": "P (Holm)"})
    st["Endpoint"] = st["Endpoint"].map({"cond_err": "Cond. error", "cov_dev": "Abs. cov. deviation", "iscore": "Interval score"})
    write(st, "TableS_statistics_GBLUP", 4)
    st2 = pd.read_csv(RESULTS_DIR / "statistics_table.csv")
    write(st2[st2.base != "GBLUP"], "TableS_statistics_other_bases", 4)
    # main Table 3: primary endpoint, R1 and R2, alternatives
    m = st[(st.Endpoint == "Cond. error") & (st.Family == "baseline") & st.Regime.isin(["R1", "R2"])].copy()

    def pf(p):
        return "< 0.001" if p < 0.001 else f"{p:.3f}"
    order = {c: i for i, c in enumerate(BASELINES)}
    m["o"] = m.Competitor.map(order)
    m = m.sort_values(["Regime", "o"])
    out = pd.DataFrame({"Regime": m.Regime, "Alternative": m.Competitor.map(lambda c: MNAME.get(c, c)),
                        "Median CE, alternative": m["Competitor median"].map(lambda x: f"{x:.3f}"),
                        "Median CE, KinCP": m["KinCP median"].map(lambda x: f"{x:.3f}"),
                        "Median difference (95% CI)": [f"{a:.3f} ({b:.3f} to {c:.3f})" for a, b, c in
                                                       zip(m["Median diff."], m["CI low"], m["CI high"])],
                        "KinCP better (units)": [f"{int(a)}/{int(n)}" for a, n in zip(m["KinCP better"], m["Units"])],
                        "Holm P": m["P (Holm)"].map(pf)})
    write(out, "Table3_paired_tests")


def table_bases(s):
    rows = []
    for b in ["GBLUP", "RKHS", "LightGBM"]:
        for reg in ["R1", "R2"]:
            g = s[(s.tag == "main") & (s.base == b) & (s.regime == reg) & (s.alpha == 0.10)]
            for m in ["SCP", "CV+", "CalPred-style", "KinCP", "KinCP-LCP"] + (["Gauss-PEV", "Bayes-GBLUP"] if b == "GBLUP" else []):
                v = g[g.method == m]
                if v.empty:
                    continue
                rows.append({"Base": b, "Regime": reg, "Method": m, "Units": len(v), "Coverage": mean_sd(v.coverage),
                             "Cond. error": mean_sd(v.cond_err), "Worst-quintile cov.": mean_sd(v.worst_bin_cov),
                             "Width": mean_sd(v.width)})
    write(pd.DataFrame(rows), "TableS_base_predictors")


def table_sim(s):
    g = s[(s.tag == "sim") & (s.alpha == 0.10)]
    if g.empty:
        return
    rows = []
    for (reg, h2, nq), gg in g.groupby(["regime", "h2", "n_qtl"]):
        for m in ["SCP", "CV+", "Gauss-PEV", "Bayes-GBLUP", "CalPred-style", "KinCP", "KinCP-LCP"]:
            v = gg[gg.method == m]
            if v.empty:
                continue
            rows.append({"Regime": reg, "h²": h2, "QTL": int(nq), "Method": m, "Replicates×genotype sets": len(v),
                         "Coverage": mean_sd(v.coverage), "Cond. error": mean_sd(v.cond_err),
                         "Worst-quintile cov.": mean_sd(v.worst_bin_cov), "Width": mean_sd(v.width)})
    write(pd.DataFrame(rows), "TableS_simulation")


def table_runtime():
    t = pd.read_csv(RESULTS_DIR / "timings.csv")
    f = t[t.alpha.isna() & (t.tag == "main") & (t.regime == "R1")].copy()
    ti = t[t.alpha.notna() & (t.tag == "main") & (t.regime == "R1") & (t.alpha == 0.10)]
    f["pools"] = f.t_pool_rand + f.t_pool_clus
    rows = []
    for (b, ds), g in f.groupby(["base", "dataset"]):
        gi = ti[(ti.base == b) & (ti.dataset == ds)]
        tb = float(g.t_bayes.mean()) if "t_bayes" in g.columns else np.nan
        rows.append({"Base": b, "Dataset": COMMON[ds], "n train": round(g.n_train.mean()),
                     "Single fit (s)": g.t_outer_fit.mean(), "Random-fold pool (s)": g.t_pool_rand.mean(),
                     "Cluster-fold pool (s)": g.t_pool_clus.mean(), "Split-conformal refit (s)": g.t_scp.mean(),
                     "All interval computations, α=0.10 (s)": gi.t_interval_all_methods.mean(),
                     "KinCP overhead vs single fit (×)": (g.pools.mean()) / max(g.t_outer_fit.mean(), 1e-9),
                     "Bayesian GBLUP, BGLR (s)": tb})
    write(pd.DataFrame(rows), "TableS_runtime", 3)


def table_sens(s):
    var = ["KinCP[h=0.25]", "KinCP", "KinCP[h=1.0]", "KinCP[h=2.0]", "KinCP[fixed-h]", "KinCP[nmin=25]", "KinCP[nmin=100]",
           "KinCP-LCP", "KinCP-LCP(fixed-h)", "KinCP-RLCP"]
    rows = []
    for reg in ["R1", "R2"]:
        g = s[(s.tag == "main") & (s.base == "GBLUP") & (s.regime == reg) & (s.alpha == 0.10)]
        for v in var:
            x = g[g.method == v]
            rows.append({"Regime": reg, "Variant": v, "Coverage": mean_sd(x.coverage), "Cond. error": mean_sd(x.cond_err),
                         "Width": mean_sd(x.width), "Share infinite": float(x.frac_inf.mean())})
    for reg in ["R1", "R2"]:
        for a in [0.05, 0.10, 0.20]:
            g = s[(s.tag == "main") & (s.base == "GBLUP") & (s.regime == reg) & (s.alpha == a)]
            for m in ["SCP", "CV+", "Gauss-PEV", "Bayes-GBLUP", "CalPred-style", "KinCP", "KinCP-LCP"]:
                x = g[g.method == m]
                rows.append({"Regime": reg, "Variant": f"{m} @ 1−α={1 - a:.2f}", "Coverage": mean_sd(x.coverage),
                             "Cond. error": mean_sd(x.cond_err), "Width": mean_sd(x.width), "Share infinite": float(x.frac_inf.mean())})
    write(pd.DataFrame(rows), "TableS_sensitivity")


def table_dedup(s):
    rows = []
    for reg in ["R1", "R2"]:
        for tag in ["main", "dedup"]:
            g = s[(s.tag == tag) & (s.base == "GBLUP") & (s.regime == reg) & (s.alpha == 0.10)]
            if tag == "main":
                g = g[g.job_id.str.endswith("12345")]
            for m in ["SCP", "CV+", "Gauss-PEV", "CalPred-style", "KinCP"]:
                x = g[g.method == m]
                if x.empty:
                    continue
                rows.append({"Regime": reg, "Data": "all individuals" if tag == "main" else "near-duplicates removed",
                             "Method": m, "Units": len(x), "Coverage": mean_sd(x.coverage), "Cond. error": mean_sd(x.cond_err),
                             "Width": mean_sd(x.width)})
    write(pd.DataFrame(rows), "TableS_dedup")


def table_units(s):
    g = s[(s.tag == "main") & (s.alpha == 0.10)]
    cols = ["base", "regime", "dataset", "trait", "method", "n", "coverage", "cov_sd_reps", "cond_err", "worst_bin_cov",
            "width", "iscore", "frac_inf"] + [f"cov_b{i}" for i in range(1, 6)]
    write(g[cols].sort_values(["base", "regime", "dataset", "trait", "method"]), "TableS_all_units", 4)


def table_decision():
    p = RESULTS_DIR / "decision_summary.json"
    if not p.exists():
        return
    d = json.load(open(p))
    rows = [dict(Regime=k.split("|")[0], Method=k.split("|")[1], **v) for k, v in d.items()]
    write(pd.DataFrame(rows), "TableS_selection", 3)


def table_supp_regimes(s):
    """Supplementary regimes: pre-specified k = 5 cluster-out (R2k5), k = 3, k = 10, and R3."""
    meths = ["Gauss-PEV", "Bayes-GBLUP", "SCP", "CV+", "CalPred-style", "KinCP", "KinCP-LCP"]
    rows = []
    for reg in ["R2k5", "R2k3", "R2k10", "R3"]:
        for b in ["GBLUP", "RKHS", "LightGBM"]:
            g = s[(s.base == b) & (s.regime == reg) & (s.alpha == 0.10) & s.tag.isin(["main", "granularity"])]
            for m in meths:
                v = g[g.method == m]
                if v.empty:
                    continue
                rows.append({"Regime": reg, "Base": b, "Method": MNAME.get(m, m), "Units": len(v),
                             "Coverage": mean_sd(v.coverage), "Cond. error": mean_sd(v.cond_err),
                             "Worst-quintile cov.": mean_sd(v.worst_bin_cov), "Width": mean_sd(v.width),
                             "Interval score": mean_sd(v.iscore)})
    write(pd.DataFrame(rows), "TableS_supplementary_regimes")


def table_competitors(s):
    rows = []
    for tag, meths in [("competitor", ["CV+", "CV+(cluster)", "CV+(rand+cluster)", "KinCP"]),
                       ("explore", ["KinCP", "KinCP-G", "KinCP-G+", "CalPred-style-G", "Mondrian-d"])]:
        for reg in ["R1", "R2"]:
            g = s[(s.tag == tag) & (s.base == "GBLUP") & (s.regime == reg) & (s.alpha == 0.10)]
            for m in meths:
                x = g[g.method == m]
                if x.empty:
                    continue
                rows.append({"Analysis": tag, "Regime": reg, "Method": m, "Units": len(x), "Coverage": mean_sd(x.coverage),
                             "Cond. error": mean_sd(x.cond_err), "Width": mean_sd(x.width)})
    write(pd.DataFrame(rows), "TableS_competitors_exploratory")


def main():
    s = pd.read_csv(RESULTS_DIR / "raw_results.csv")
    table1()
    summary_table(s, BASELINES, "Table2_calibration_GBLUP", compact=True)
    summary_table(s, BASELINES, "TableS_calibration_GBLUP_full")
    table_stats()
    summary_table(s, ABL, "TableS_ablation", namemap=ABL_NAME)
    table_bases(s)
    table_sim(s)
    table_runtime()
    table_sens(s)
    table_dedup(s)
    table_units(s)
    table_decision()
    table_supp_regimes(s)
    table_competitors(s)


if __name__ == "__main__":
    main()
