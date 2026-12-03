"""Assemble GENETICS supplementary files and check size limits (<= 2 MB each, <= 10 MB total).

File S1: pre-specified design + deviation log (PDF, via headless Chromium; Markdown copy kept)
File S2: supplementary tables (XLSX, one sheet per table; all machine-generated)
File S3: code archive (ZIP of code/ without data, caches and per-job outputs)
"""
from __future__ import annotations

import json
import subprocess
import sys
import zipfile
from pathlib import Path

import markdown
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_pdf import CSS, chromium  # noqa: E402
from kincp.utils import CODE_ROOT, PKG_ROOT, RESULTS_DIR, TAB_DIR, dump_json  # noqa: E402

SUP = PKG_ROOT / "supplementary"
MB = 2 ** 20


SUPP_FIGS = [
    ("Figure S2", "FigS1_group_coverage",
     "Coverage of 90% intervals within held-out groups under leave-one-group-out validation (R2; GBLUP). Each point is "
     "one held-out group of one dataset × trait unit, plotted against the group's mean residual (systematic "
     "prediction bias, in phenotypic SD). Groups with larger absolute bias have lower coverage under every method."),
    ("Figure S5", "FigS2_runtime",
     "Computational cost of KinCP against training-set size (maize genotypes, simulated trait, one CPU thread, three "
     "replicates; mean ± SD). (A) Wall time of one REML-based GBLUP fit, of the two calibration pools and of computing "
     "KinCP intervals for 300 candidates. (B) Peak memory."),
    ("Figure S4", "FigS3_sensitivity",
     "Sensitivity analyses (GBLUP). (A) Relatedness-conditional coverage error of KinCP for bandwidth multipliers "
     "0.25–2, without the mass floor and with floors n_min = 25 and 100. (B) Coverage minus nominal coverage at "
     "1 − α = 0.80, 0.90 and 0.95."),
    ("Figure S6", "FigS4_error_analysis",
     "Error analysis under leave-one-group-out validation (GBLUP): marginal coverage of each unit against (A) the excess "
     "kurtosis of the phenotype and (B) the predictive ability of GBLUP."),
    ("Figure S1", "FigS5_statistics_forest",
     "Paired comparison of the relatedness-conditional coverage error, alternative minus KinCP (GBLUP; positive values "
     "favour KinCP), under R1, R2 and the pre-specified k = 5 cluster-out regime (R2k5). Median paired differences with "
     "95% bootstrap confidence intervals; asterisks mark Holm-adjusted P < 0.05."),
    ("Figure S7", "FigS6_selection",
     "Interval validity among the top 10% of candidates selected by predicted value (GBLUP): (A) coverage and (B) share "
     "of selected candidates below the lower bound."),
    ("Figure S3", "FigS7_conditional_coverage_supp",
     "Coverage by quintile of relatedness under the supplementary regimes: random cross-validation with the training set "
     "halved (R3) and the pre-specified cluster-out regime with k = 5 clusters in every dataset (R2k5), GBLUP."),
]
SUPP_FIGS.sort(key=lambda f: int(f[0].split("S")[1]))   # numbered in order of first citation in the main text


def file_s1():
    import base64
    import io
    from PIL import Image
    from kincp.utils import FIG_DIR
    import build_revision as br
    nums = json.load(open(RESULTS_DIR / "key_numbers_rev.json"))
    figs = []
    for lab, f, leg in SUPP_FIGS:
        im = Image.open(FIG_DIR / f"{f}.png").convert("RGB")
        if im.width > 1800:
            im = im.resize((1800, int(im.height * 1800 / im.width)), Image.LANCZOS)
        buf = io.BytesIO()
        im.save(buf, "JPEG", quality=82, optimize=True)
        uri = "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode()
        figs.append(f"<div style='page-break-inside:avoid'><img src='{uri}'/>\n\n**{lab}.** {leg}</div>")
    supp = (SUP / "S_revision_supplement.md").read_text().replace("{{supp_figures}}", "\n\n".join(figs))
    supp = br.fill(supp, nums)
    md = ("# File S1. Supplementary methods, supplementary figures, pre-specified study design and log of deviations\n\n"
          "P N Bhargav Teja and Divya Meena S, *Relatedness-aware calibration of genomic prediction intervals* (GENETICS).\n\n")
    md += supp
    md += "\n\n" + (SUP / "S0_preregistered_design.md").read_text().replace("# Pre-specified", "## Pre-specified", 1)
    md += "\n\n" + (SUP / "S9_deviations.md").read_text().replace("# Deviations", "## Deviations", 1)
    (SUP / "File_S1_design_and_deviations.md").unlink(missing_ok=True)
    (SUP / "File_S1_supplementary.md").write_text(md)
    html = SUP / "File_S1.html"
    body = subprocess.run(["pandoc", "-f", "markdown+pipe_tables+superscript+subscript+raw_html", "-t", "html"],
                          input=md, capture_output=True, text=True, check=True).stdout
    html.write_text(f"<!doctype html><html><head><meta charset='utf-8'><style>{CSS}</style></head><body>"
                    f"{body}</body></html>")
    (SUP / "File_S1_design_and_deviations.pdf").unlink(missing_ok=True)
    pdf = SUP / "File_S1.pdf"
    subprocess.run([chromium(), "--headless", "--no-sandbox", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={pdf}", html.as_uri()], check=True, capture_output=True, timeout=300)
    html.unlink()
    return pdf


def file_s2():
    def rd(p):
        return pd.read_csv(p) if Path(p).exists() else pd.DataFrame()
    spec = [
        ("S1_all_units", TAB_DIR / "TableS_all_units.csv", "Per dataset × trait unit: all methods, base predictors and regimes (alpha = 0.10)"),
        ("S2_groups", TAB_DIR / "TableS_groups.csv", "Deployment groups per dataset: rule, k, sizes, relatedness within/between groups, silhouette curve"),
        ("S3_traits", TAB_DIR / "TableS_traits.csv", "Traits: records, REML and Bayesian heritability, GBLUP predictive ability"),
        ("S4_calibration_full", TAB_DIR / "TableS_calibration_GBLUP_full.csv", "Calibration summary, GBLUP, all methods incl. units and coverage deviation"),
        ("S5_stats_GBLUP", TAB_DIR / "TableS_statistics_GBLUP.csv", "Paired Wilcoxon tests, GBLUP, all endpoints, regimes and families"),
        ("S6_stats_RKHS_LightGBM", TAB_DIR / "TableS_statistics_other_bases.csv", "Paired Wilcoxon tests, RKHS and LightGBM"),
        ("S7_stats_species", RESULTS_DIR / "statistics_species.csv", "Species-level paired tests (10 units)"),
        ("S8_ablation", TAB_DIR / "TableS_ablation.csv", "Ablation of KinCP components (Figure 6)"),
        ("S9_base_predictors", TAB_DIR / "TableS_base_predictors.csv", "Calibration with RKHS and LightGBM (Figure 7)"),
        ("S10_simulation", TAB_DIR / "TableS_simulation.csv", "Simulation on real genotypes (Figure 8)"),
        ("S11_pev_calibration", RESULTS_DIR / "pev_calibration.csv", "Calibration of d for true genetic values (simulation)"),
        ("S12_supp_regimes", TAB_DIR / "TableS_supplementary_regimes.csv", "R3, R2k5 (pre-specified k = 5), k = 3 and k = 10 regimes"),
        ("S13_sensitivity", TAB_DIR / "TableS_sensitivity.csv", "Bandwidth, mass floor, nominal level and LCP/RLCP variants"),
        ("S14_maxkin_endpoint", RESULTS_DIR / "alt_relatedness_statistics.csv", "Conditional coverage on quintiles of maximum genomic relationship"),
        ("S15_oracle_rescaling", RESULTS_DIR / "oracle_inflation_statistics.csv", "Oracle width rescaling"),
        ("S16_group_coverage", RESULTS_DIR / "group_coverage.csv", "Coverage and bias per held-out group (R2)"),
        ("S17_group_summary", None, "Summary of within-group heterogeneity per method"),
        ("S18_competitors", TAB_DIR / "TableS_competitors_exploratory.csv", "Group CV+ competitors and exploratory variants (KinCP-G, Mondrian)"),
        ("S19_dedup", TAB_DIR / "TableS_dedup.csv", "Near-duplicate removal"),
        ("S20_runtime", TAB_DIR / "TableS_runtime.csv", "Per-fold runtime in the main runs, including BGLR"),
        ("S21_scaling", RESULTS_DIR / "scaling.csv", "Controlled single-thread scaling benchmark"),
        ("S22_selection", TAB_DIR / "TableS_selection.csv", "Selection-conditional analysis (top 10%)"),
        ("S23_error_units", RESULTS_DIR / "error_analysis_units.csv", "Error analysis per unit"),
    ]
    sheets = {}
    for name, path, _ in spec:
        if path is None:
            gs = json.load(open(RESULTS_DIR / "group_summary.json"))
            sheets[name] = pd.DataFrame([dict(method=k, **v) for k, v in gs.items()])
        else:
            sheets[name] = rd(path)
    readme = pd.DataFrame({"sheet": [s[0] for s in spec], "content": [s[2] for s in spec]})
    out = SUP / "File_S2_supplementary_tables.xlsx"
    with pd.ExcelWriter(out) as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name[:31], index=False)
    return out


def file_s3():
    out = SUP / "File_S3_code.zip"
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(CODE_ROOT.rglob("*")):
            rel = p.relative_to(CODE_ROOT)
            top_level_excluded = rel.parts[0] in ("data", "cache")
            if p.is_file() and not top_level_excluded and not any(part in ("__pycache__", ".pytest_cache") for part in rel.parts):
                z.write(p, Path("code") / rel)
    return out


def main():
    files = [file_s1(), file_s2(), file_s3()]
    sizes = {f.name: round(f.stat().st_size / MB, 3) for f in files}
    report = dict(sizes_mb=sizes, total_mb=round(sum(sizes.values()), 3),
                  each_le_2mb=all(v <= 2 for v in sizes.values()), total_le_10mb=sum(sizes.values()) <= 10)
    dump_json(report, SUP / "supplement_size_check.json")
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
