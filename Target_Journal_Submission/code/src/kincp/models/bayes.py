"""Fully Bayesian GBLUP (revision; Reviewer 1).

The model is BGLR's RKHS regression with K = G (Perez and de los Campos 2014):
    y = 1 mu + g + e,  g ~ N(0, s2g G),  e ~ N(0, s2e I),
flat prior on mu and BGLR's default scaled-inverse chi-square priors on s2g and s2e.
BGLR (R) samples (s2g, s2e) from their posterior given the training phenotypes. Conditional on one
draw, the posterior predictive distribution of a candidate's phenotype is exactly Gaussian,
    y_j | y_T, s2g, s2e ~ N( BLUP_j(delta), s2g * d_j(delta) + s2e ),   delta = s2e / s2g,
with d_j from Eq. (1) (universal kriging = flat prior on mu). The posterior predictive distribution is
therefore the equal-weight mixture of these Gaussians over the MCMC draws (a Rao-Blackwellised form of
sampling the candidates' genetic values, which BGLR would do if their phenotypes were coded as missing).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy import linalg

R_SCRIPT = Path(__file__).resolve().parents[3] / "scripts" / "R" / "bglr_gblup.R"
BGLR_SETTINGS = dict(n_iter=5000, burn_in=1000, thin=4)


def cached_draws(key_arrays, eig_vectors, eig_values, y, seed):
    """BGLR draws cached by training set and phenotypes (outer folds repeat across R2 seeds and tags)."""
    import hashlib
    from ..utils import RESULTS_DIR
    h = hashlib.sha1()
    for a in key_arrays:
        h.update(np.ascontiguousarray(a).tobytes())
    h.update(np.round(np.asarray(y, float), 10).tobytes())
    h.update(str(BGLR_SETTINGS).encode())
    cdir = RESULTS_DIR / "bglr_cache"
    cdir.mkdir(parents=True, exist_ok=True)
    f = cdir / f"{h.hexdigest()[:20]}.npz"
    if f.exists():
        z = np.load(f)
        return dict(s2g=z["s2g"], s2e=z["s2e"], post_mean=z["post_mean"])
    dr = bglr_variance_draws(eig_vectors, eig_values, y, seed)
    np.savez(f, **dr)
    return dr


def bglr_variance_draws(eig_vectors, eig_values, y, seed, n_iter=None, burn_in=None, thin=None):
    n_iter = n_iter or BGLR_SETTINGS["n_iter"]
    burn_in = burn_in or BGLR_SETTINGS["burn_in"]
    thin = thin or BGLR_SETTINGS["thin"]
    tmp = Path(tempfile.mkdtemp(prefix="bglr_"))
    try:
        np.asfortranarray(eig_vectors, dtype=np.float64).ravel(order="F").tofile(tmp / "eig_vectors.bin")
        np.asarray(eig_values, dtype=np.float64).tofile(tmp / "eig_values.bin")
        np.asarray(y, dtype=np.float64).tofile(tmp / "y.bin")
        (tmp / "dims.txt").write_text(f"{eig_vectors.shape[0]} {eig_vectors.shape[1]}\n")
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        subprocess.run(["Rscript", str(R_SCRIPT), str(tmp), str(n_iter), str(burn_in), str(thin), str(seed)],
                       check=True, env=env, capture_output=True)
        dr = np.genfromtxt(tmp / "draws.csv", delimiter=",", names=True)
        pm = np.loadtxt(tmp / "posterior_means.txt")
        return dict(s2e=np.asarray(dr["varE"]), s2g=np.asarray(dr["varU"]), post_mean=pm)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def predictive_components(G: np.ndarray, T: np.ndarray, U: np.ndarray, y: np.ndarray, s2g: np.ndarray,
                          s2e: np.ndarray, eig=None, max_draws: int = 1000):
    """Per-draw conditional predictive mean and SD for candidates U: arrays (n_draws, n_U)."""
    if eig is None:
        lam, Q = linalg.eigh(G[np.ix_(T, T)], check_finite=False)
    else:
        lam, Q = eig
    lam = np.maximum(lam, 0.0)
    if len(s2g) > max_draws:
        idx = np.linspace(0, len(s2g) - 1, max_draws).round().astype(int)
        s2g, s2e = s2g[idx], s2e[idx]
    delta = s2e / s2g
    Bm = Q.T @ G[np.ix_(T, U)]                     # (n_T, n_U)
    u1 = Q.T @ np.ones(len(T))
    uy = Q.T @ y
    Hinv = 1.0 / (lam[:, None] + delta[None, :])   # (n_T, D)
    oVo = (u1 ** 2) @ Hinv                         # (D,)
    oVy = (u1 * uy) @ Hinv
    mu = oVy / oVo
    resid = uy[:, None] - u1[:, None] * mu[None, :]
    m = mu[:, None] + (Hinv * resid).T @ Bm        # (D, n_U)
    kVk = Hinv.T @ (Bm ** 2)                       # (D, n_U)
    oVk = (Hinv * u1[:, None]).T @ Bm              # (D, n_U)
    d = np.diag(G)[U][None, :] - kVk + (1 - oVk) ** 2 / oVo[:, None]
    d = np.maximum(d, 1e-12)
    s = np.sqrt(s2g[:, None] * d + s2e[:, None])
    return dict(m=m, s=s, s2g=s2g, s2e=s2e)
