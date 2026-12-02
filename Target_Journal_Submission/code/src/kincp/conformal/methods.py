"""Prediction-interval methods compared in the study.

Notation (one outer fold): T = training individuals, U = test (deployment) individuals.
  yhat[U]    full-training-set prediction of the base model
  d[U]       relatedness covariate (GBLUP PEV in s2g units) of U w.r.t. T
  s2g, s2e   REML variance components of GBLUP fitted on T (outer fold only)
Calibration pools of out-of-fold residuals inside T:
  pool 'rand': random K-fold cross-fitting in T          -> (res, d, fold)
  pool 'clus': genomic-cluster K-fold cross-fitting in T -> (res, d, fold)
For each pooled residual, d is measured w.r.t. the inner training subset that produced it.

KinCP (proposed) = A + B + C:
  A  calibration pool = rand U clus, i.e. it spans close-relative and distant-relative residuals;
  B  normalised nonconformity score  s = |res| / sqrt(s2g*d + s2e);
  C  localisation of the conformal quantile in log(d) with a Gaussian kernel,
     q(d_j) = weighted (1-alpha) quantile of {s_i} with weights w_i = exp(-(log d_i - log d_j)^2 / (2h^2)),
     plus a point mass w=1 at +infinity for the test point (weighted CP, Tibshirani et al. 2019; localized CP, Guan 2023).
Interval: yhat_j +/- q(d_j) * sqrt(s2g*d_j + s2e).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import optimize, stats


@dataclass
class FoldData:
    yhat: np.ndarray                 # base predictions for U (full T fit)
    d: np.ndarray                    # relatedness covariate of U w.r.t. T
    s2g: float
    s2e: float
    pools: dict                      # name -> dict(res, d, fold)
    cvplus_pred: np.ndarray | None = None   # (n_U, K) predictions of the random inner-fold models at U
    scp: dict | None = None          # dict(res, d_cal, yhat, d_test) for split conformal (random 80/20)
    extra: dict = field(default_factory=dict)


def conformal_quantile(scores: np.ndarray, alpha: float) -> float:
    """Split-conformal quantile: ceil((1-alpha)(n+1))-th smallest score (inf if it does not exist)."""
    n = len(scores)
    k = int(np.ceil((1 - alpha) * (n + 1)))
    if k > n:
        return np.inf
    return float(np.partition(scores, k - 1)[k - 1])


def weighted_quantiles(scores: np.ndarray, W: np.ndarray, alpha: float, w_test: float | np.ndarray = 1.0) -> np.ndarray:
    """Row-wise weighted conformal quantile. W has shape (n_test, n_cal); the test point's own
    weight w_test goes to +inf. Returns, per row, the smallest s with
    sum_i W_i 1{s_i <= s} / (sum_i W_i + w_test) >= 1 - alpha."""
    order = np.argsort(scores)
    s_sorted = scores[order]
    Ws = W[:, order]
    cw = np.cumsum(Ws, axis=1)
    tot = cw[:, -1] + w_test
    ok = cw >= (1 - alpha) * tot[:, None]
    idx = np.argmax(ok, axis=1)
    has = ok[np.arange(len(idx)), idx]
    q = np.where(has, s_sorted[idx], np.inf)
    return q


def sigma_of_d(d: np.ndarray, s2g: float, s2e: float) -> np.ndarray:
    return np.sqrt(s2g * d + s2e)


# --------------------------------------------------------------------------- baselines
def gauss_pev(fd: FoldData, alpha: float):
    z = stats.norm.ppf(1 - alpha / 2)
    h = z * sigma_of_d(fd.d, fd.s2g, fd.s2e)
    return fd.yhat - h, fd.yhat + h


def gauss_homosc(fd: FoldData, alpha: float):
    z = stats.norm.ppf(1 - alpha / 2)
    sd = np.std(fd.pools["rand"]["res"], ddof=1)
    return fd.yhat - z * sd, fd.yhat + z * sd


def split_conformal(fd: FoldData, alpha: float):
    q = conformal_quantile(np.abs(fd.scp["res"]), alpha)
    return fd.scp["yhat"] - q, fd.scp["yhat"] + q


def norm_split_conformal(fd: FoldData, alpha: float):
    sc = np.abs(fd.scp["res"]) / sigma_of_d(fd.scp["d_cal"], fd.s2g, fd.s2e)
    q = conformal_quantile(sc, alpha)
    h = q * sigma_of_d(fd.scp["d_test"], fd.s2g, fd.s2e)
    return fd.scp["yhat"] - h, fd.scp["yhat"] + h


def cv_plus(fd: FoldData, alpha: float, which: str = "rand"):
    """CV+ (Barber, Candes, Ramdas & Tibshirani 2021). which = 'rand' (random K-fold models), 'clus'
    (genomic-cluster folds, i.e. group CV+), or 'both' (union of the two cross-fits; each training
    individual contributes one score per scheme)."""
    if which == "both":
        pr, pc = fd.pools["rand"], fd.pools["clus"]
        R = np.abs(np.concatenate([pr["res"], pc["res"]]))
        P = np.hstack([fd.cvplus_pred[:, pr["fold"]], fd.extra["cvplus_clus"][:, pc["fold"]]])
    else:
        pool = fd.pools[which]
        R = np.abs(pool["res"])
        Pm = fd.cvplus_pred if which == "rand" else fd.extra["cvplus_clus"]
        P = Pm[:, pool["fold"]]                     # (n_U, n_T) prediction of the model that excluded i
    n = len(R)
    k_lo = int(np.floor(alpha * (n + 1)))
    k_hi = int(np.ceil((1 - alpha) * (n + 1)))
    lo_vals = P - R[None, :]
    hi_vals = P + R[None, :]
    lo = np.full(P.shape[0], -np.inf) if k_lo < 1 else np.partition(lo_vals, k_lo - 1, axis=1)[:, k_lo - 1]
    hi = np.full(P.shape[0], np.inf) if k_hi > n else np.partition(hi_vals, k_hi - 1, axis=1)[:, k_hi - 1]
    return lo, hi


def _pool(fd: FoldData, which: tuple[str, ...]):
    res = np.concatenate([fd.pools[w]["res"] for w in which])
    d = np.concatenate([fd.pools[w]["d"] for w in which])
    return res, d


def calpred_style(fd: FoldData, alpha: float, which=("rand", "clus")):
    """Heteroscedastic Gaussian calibration in the spirit of CalPred (Hou et al. 2024):
    res ~ N(m0 + m1 c, exp(2(a + b c))) with context c = standardised log d, fitted by ML on the pool."""
    res, d = _pool(fd, which)
    ld = np.log(d)
    mu_c, sd_c = ld.mean(), ld.std() + 1e-12
    c = (ld - mu_c) / sd_c

    def nll(th):
        m0, m1, a, b = th
        s = np.exp(a + b * c)
        return np.sum(np.log(s) + 0.5 * ((res - m0 - m1 * c) / s) ** 2)

    th0 = np.array([res.mean(), 0.0, np.log(res.std() + 1e-9), 0.0])
    th = optimize.minimize(nll, th0, method="L-BFGS-B").x
    ct = (np.log(fd.d) - mu_c) / sd_c
    m = th[0] + th[1] * ct
    s = np.exp(th[2] + th[3] * ct)
    z = stats.norm.ppf(1 - alpha / 2)
    return fd.yhat + m - z * s, fd.yhat + m + z * s


def localization_weights(diff: np.ndarray, h0: float, n_min: float | None, grow: float = 1.25,
                         max_iter: int = 60) -> np.ndarray:
    """Gaussian kernel weights in log(d) (weight 1 at zero distance, i.e. the test point's own weight).
    If n_min is given, the bandwidth of each test row is widened (h <- 1.25 h) until the total calibration
    weight sum_i w_i reaches n_min (the calibration mass measured in units of the test point's weight,
    which is what enters the weighted conformal quantile). The bandwidth therefore depends only on
    relatedness covariates, never on scores or outcomes."""
    h = np.full(diff.shape[0], h0, dtype=float)
    W = np.exp(-0.5 * (diff / h[:, None]) ** 2)
    if n_min is None:
        return W
    for _ in range(max_iter):
        bad = W.sum(1) < n_min
        if not bad.any():
            break
        h[bad] *= grow
        W[bad] = np.exp(-0.5 * (diff[bad] / h[bad, None]) ** 2)
    return W


from ..utils import STUDY  # noqa: E402

N_MIN_DEFAULT = STUDY["kincp"]["mass_floor_n_min"]
H_MULT_DEFAULT = STUDY["kincp"]["bandwidth_multiplier"]


def kincp(fd: FoldData, alpha: float, A: bool = True, B: bool = True, C: bool = True, h_mult: float = H_MULT_DEFAULT,
          return_q: bool = False, n_min: float | None = N_MIN_DEFAULT, pool_names: tuple | None = None):
    """KinCP and its ablations (A: relatedness-diverse pool, B: PEV-normalised score, C: localisation)."""
    which = pool_names or (("rand", "clus") if A else ("rand",))
    res, d = _pool(fd, which)
    if B:
        sc = np.abs(res) / sigma_of_d(d, fd.s2g, fd.s2e)
        scale = sigma_of_d(fd.d, fd.s2g, fd.s2e)
    else:
        sc = np.abs(res)
        scale = np.ones_like(fd.d)
    if C and np.isfinite(h_mult):
        ld = np.log(d)
        h0 = h_mult * (ld.std() + 1e-12)
        diff = np.log(fd.d)[:, None] - ld[None, :]
        W = localization_weights(diff, h0, n_min)
        q = weighted_quantiles(sc, W, alpha, w_test=1.0)
    else:
        q = np.full(len(fd.d), conformal_quantile(sc, alpha))
    lo, hi = fd.yhat - q * scale, fd.yhat + q * scale
    if return_q:
        return lo, hi, q
    return lo, hi


def mondrian_bins(fd: FoldData, alpha: float, n_bins: int = 5, which=("rand", "clus")):
    """Mondrian (category-conditional; Vovk 2013) alternative to localisation C: pool A, PEV-normalised
    scores, separate conformal quantiles within quintile bins of log d (bin edges from the pool)."""
    res, d = _pool(fd, which)
    sc = np.abs(res) / sigma_of_d(d, fd.s2g, fd.s2e)
    edges = np.quantile(np.log(d), np.linspace(0, 1, n_bins + 1))[1:-1]
    bp = np.digitize(np.log(d), edges)
    bt = np.digitize(np.log(fd.d), edges)
    q = np.empty(len(fd.d))
    for b in range(n_bins):
        q[bt == b] = conformal_quantile(sc[bp == b], alpha)
    h = q * sigma_of_d(fd.d, fd.s2g, fd.s2e)
    return fd.yhat - h, fd.yhat + h


ABLATIONS = {
    "KinCP": dict(A=True, B=True, C=True),
    "KinCP-A": dict(A=False, B=True, C=True),
    "KinCP-B": dict(A=True, B=False, C=True),
    "KinCP-C": dict(A=True, B=True, C=False),
    "KinCP-AB": dict(A=False, B=False, C=True),
    "KinCP-AC": dict(A=False, B=True, C=False),
    "KinCP-BC": dict(A=True, B=False, C=False),
    "KinCP-ABC": dict(A=False, B=False, C=False),   # = random-fold OOF residual quantile (PredInterval-like)
}


def all_intervals(fd: FoldData, alpha: float, base: str, h_mults=(0.25, 1.0, 2.0)) -> dict:
    out = {}
    if base == "GBLUP":
        out["Gauss-PEV"] = gauss_pev(fd, alpha)
    out["Gauss-homosc"] = gauss_homosc(fd, alpha)
    out["SCP"] = split_conformal(fd, alpha)
    out["NormCP"] = norm_split_conformal(fd, alpha)
    out["CV+"] = cv_plus(fd, alpha)
    out["CalPred-style"] = calpred_style(fd, alpha, ("rand", "clus"))
    out["CalPred-style(rand)"] = calpred_style(fd, alpha, ("rand",))
    for name, flags in ABLATIONS.items():
        out[name] = kincp(fd, alpha, **flags)
    for hm in h_mults:
        out[f"KinCP[h={hm}]"] = kincp(fd, alpha, h_mult=hm)
    if "glob" in fd.pools:   # exploratory variants (not part of the pre-specified comparison)
        out["KinCP-G"] = kincp(fd, alpha, pool_names=("rand", "glob"))
        out["KinCP-G+"] = kincp(fd, alpha, pool_names=("rand", "clus", "glob"))
        out["CalPred-style-G"] = calpred_style(fd, alpha, ("rand", "glob"))
        out["Mondrian-d"] = mondrian_bins(fd, alpha)
    if "cvplus_clus" in fd.extra:   # Reviewer 8 competitors
        out["CV+(cluster)"] = cv_plus(fd, alpha, "clus")
        out["CV+(rand+cluster)"] = cv_plus(fd, alpha, "both")
    # revision: calibrated localisation (Guan 2023 LCP level; Hore and Barber 2025 RLCP) and Bayesian GBLUP
    out["KinCP-LCP"] = kincp_lcp(fd, alpha)
    out["KinCP-LCP(fixed-h)"] = kincp_lcp(fd, alpha, n_min=None)
    out["KinCP-RLCP"] = kincp_rlcp(fd, alpha, seed=int(fd.extra.get("seed", 0)))
    if "bayes" in fd.extra:
        out["Bayes-GBLUP"] = bayes_gblup(fd, alpha)
    if h_mults:   # sensitivity: fixed bandwidth (no effective-sample-size floor) and other floors
        out["KinCP[fixed-h]"] = kincp(fd, alpha, n_min=None)
        out["KinCP[nmin=25]"] = kincp(fd, alpha, n_min=25)
        out["KinCP[nmin=100]"] = kincp(fd, alpha, n_min=100)
    return out


# --------------------------------------------------------------------------- revision: calibrated localisation
def _kernel(a: np.ndarray, b: np.ndarray, h: float) -> np.ndarray:
    return np.exp(-0.5 * ((a[:, None] - b[None, :]) / h) ** 2)


def _row_bandwidths(x_rows: np.ndarray, x_pool: np.ndarray, h0: float, n_min: float | None,
                    grow: float = 1.25, max_iter: int = 60, chunk: int = 1024) -> np.ndarray:
    """Per-row bandwidth: h0 widened (x1.25) until the row's pool weight sum reaches n_min (as in KinCP)."""
    h = np.full(len(x_rows), h0, dtype=float)
    if n_min is None:
        return h
    for a in range(0, len(x_rows), chunk):
        diff = x_rows[a:a + chunk, None] - x_pool[None, :]
        hh = h[a:a + chunk]
        for _ in range(max_iter):
            bad = np.exp(-0.5 * (diff / hh[:, None]) ** 2).sum(1) < n_min
            if not bad.any():
                break
            hh[bad] *= grow
        h[a:a + chunk] = hh
    return h


def kincp_lcp(fd: FoldData, alpha: float, h_mult: float = H_MULT_DEFAULT, which=("rand", "clus"),
              n_min: float | None = N_MIN_DEFAULT, chunk: int = 512, return_q: bool = False):
    """KinCP with the level calibration of localised conformal prediction (Guan 2023, Biometrika).

    Localiser for pool member i: H_i(x') = exp(-(x_i - x')^2 / (2 h_i^2)) on x = log d. With n_min=None
    every h_i equals h = h_mult * SD(log d_pool) (a fixed localiser; exact LCP). With the default mass
    floor, h_i is widened as in KinCP (pool-based; the candidate changes a row's weight sum by at most 1,
    so the construction is approximately symmetric). For i = 1..n+1 let F_i be the H_i-weighted
    distribution of the n+1 scores. Guan's calibrated level tau is the smallest value with
        sum_{i=1}^{n+1} 1{ s_i <= Q(tau; F_i) } >= (1 - alpha)(n + 1),
    and the interval is {y : s_{n+1}(y) <= Q(tau; F_{n+1})}, which has marginal coverage >= 1 - alpha
    under exchangeability of the n + 1 pairs (x, s). The candidate's score is unknown; we place it below
    every pool score in F_i (i <= n) and drop the (n+1)-th indicator. Both choices can only raise tau, so
    the interval contains the exact LCP interval. KinCP itself uses tau = 1 - alpha.
    """
    res, d = _pool(fd, which)
    s = np.abs(res) / sigma_of_d(d, fd.s2g, fd.s2e)
    x = np.log(d)
    h0 = h_mult * (x.std() + 1e-12)
    order = np.argsort(s, kind="stable")
    s_sorted, x_sorted = s[order], x[order]
    n = len(s)
    h_pool = _row_bandwidths(x_sorted, x_sorted, h0, n_min)
    B = np.empty(n)   # weight of pool scores strictly below s_i under H_i
    S = np.empty(n)   # total pool weight under H_i
    for a in range(0, n, chunk):
        Hc = np.exp(-0.5 * ((x_sorted[a:a + chunk, None] - x_sorted[None, :]) / h_pool[a:a + chunk, None]) ** 2)
        cs = np.cumsum(Hc, axis=1)
        rows = np.arange(Hc.shape[0])
        pos = a + rows
        B[a:a + chunk] = np.where(pos > 0, cs[rows, np.maximum(pos - 1, 0)], 0.0)
        S[a:a + chunk] = cs[:, -1]
    K = int(np.ceil((1 - alpha) * (n + 1)))
    xt = np.log(fd.d)
    q = np.empty(len(xt))
    tau_all = np.empty(len(xt))
    for a in range(0, len(xt), chunk):
        xa = xt[a:a + chunk]
        Hin = np.exp(-0.5 * ((x_sorted[None, :] - xa[:, None]) / h_pool[None, :]) ** 2)   # H_i(x_{n+1})
        c = (B[None, :] + Hin) / (S[None, :] + Hin)
        tau = np.full(len(xa), np.inf) if K > n else np.partition(c, K - 1, axis=1)[:, K - 1]
        Wt = localization_weights(xa[:, None] - x_sorted[None, :], h0, n_min)          # H_{n+1}(x_i)
        cw = np.cumsum(Wt, axis=1) / (Wt.sum(1, keepdims=True) + 1.0)
        ok = cw > tau[:, None]
        idx = np.argmax(ok, axis=1)
        has = ok[np.arange(len(idx)), idx]
        q[a:a + chunk] = np.where(has, s_sorted[idx], np.inf)
        tau_all[a:a + chunk] = tau
    fd.extra.setdefault("lcp_tau", []).append(float(np.median(tau_all)))
    scale = sigma_of_d(fd.d, fd.s2g, fd.s2e)
    lo, hi = fd.yhat - q * scale, fd.yhat + q * scale
    return (lo, hi, q) if return_q else (lo, hi)


def kincp_rlcp(fd: FoldData, alpha: float, h_mult: float = H_MULT_DEFAULT, which=("rand", "clus"), seed: int = 0):
    """KinCP with randomly-localised conformal prediction (RLCP; Hore and Barber 2025, JRSSB).

    For candidate j, draw x~ = log d_j + h * eps (eps ~ N(0, 1)) and weight pool members and the
    candidate by H(x~, .). The weighted (1 - alpha) quantile with the candidate's mass at +inf gives
    finite-sample marginal coverage under exchangeability, with localisation in log d."""
    res, d = _pool(fd, which)
    s = np.abs(res) / sigma_of_d(d, fd.s2g, fd.s2e)
    x = np.log(d)
    h = h_mult * (x.std() + 1e-12)
    rng = np.random.default_rng(seed)
    xt = np.log(fd.d)
    xr = xt + h * rng.standard_normal(len(xt))
    W = _kernel(xr, x, h)
    w_test = np.exp(-0.5 * ((xr - xt) / h) ** 2)
    q = weighted_quantiles(s, W, alpha, w_test=w_test)
    scale = sigma_of_d(fd.d, fd.s2g, fd.s2e)
    return fd.yhat - q * scale, fd.yhat + q * scale


# --------------------------------------------------------------------------- revision: Bayesian GBLUP (BGLR)
def mixture_normal_quantiles(m: np.ndarray, s: np.ndarray, probs, iters: int = 60) -> list:
    """Quantiles of equal-weight Gaussian mixtures. m, s: (n_draws, n_cand). Bisection per candidate."""
    out = []
    lo0 = (m - 8 * s).min(0)
    hi0 = (m + 8 * s).max(0)
    for p in probs:
        lo, hi = lo0.copy(), hi0.copy()
        for _ in range(iters):
            mid = 0.5 * (lo + hi)
            F = stats.norm.cdf((mid[None, :] - m) / s).mean(0)
            big = F > p
            hi = np.where(big, mid, hi)
            lo = np.where(big, lo, mid)
        out.append(0.5 * (lo + hi))
    return out


def bayes_gblup(fd: FoldData, alpha: float):
    """Equal-tailed posterior predictive interval of fully Bayesian GBLUP (BGLR, RKHS model with K = G).
    fd.extra['bayes'] holds per-draw conditional predictive means and SDs (n_draws, n_U)."""
    b = fd.extra["bayes"]
    lo, hi = mixture_normal_quantiles(b["m"], b["s"], (alpha / 2, 1 - alpha / 2))
    return lo, hi
