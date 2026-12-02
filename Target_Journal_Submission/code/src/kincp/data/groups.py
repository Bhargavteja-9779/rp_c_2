"""Dataset-specific deployment groups for cluster-out validation (revision; Reviewer 2).

Rule, applied to genotypes only and fixed before the revised experiments were run:
  * eastern oyster: the four F2 families encoded in the EasyGeSe identifiers (pedigree groups);
  * every other dataset: k-means (10 restarts, seed 2026) on the first ten genotype principal
    components, with k in 2..10 chosen to maximise the mean silhouette width. Groups with fewer than
    max(20, 2% of n) individuals are too small to estimate quintile-conditional coverage; they are never
    held out and remain in every training set (k must leave at least two groups that can be held out).
The output records, per group, its size and genomic relationships (VanRaden G): the mean relationship
within the group, the mean relationship between the group and all other individuals, and the mean over
group members of the maximum standardised relationship to any individual outside the group.
"""
from __future__ import annotations

import json

import numpy as np
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

from ..preprocessing.genomic import standardized_relationship
from ..utils import CACHE_DIR, dump_json
from .prepare import prepare

K_RANGE = range(2, 11)


def _families(ids) -> np.ndarray:
    fam = np.array([str(i).split("_")[0] for i in ids])
    return np.unique(fam, return_inverse=True)[1].astype(int)


def choose_groups(name: str, force: bool = False) -> dict:
    path = CACHE_DIR / name / "groups.json"
    if path.exists() and not force:
        g = json.load(open(path))
        g["labels"] = np.asarray(g["labels"], dtype=int)
        return g
    geno = prepare(name)
    pcs, G = geno["pcs"], geno["G"]
    n = len(pcs)
    min_size = max(20, int(np.ceil(0.02 * n)))
    sil = {}
    labs = {}
    for k in K_RANGE:
        lab = KMeans(n_clusters=k, n_init=10, random_state=2026).fit_predict(pcs)
        labs[k] = lab
        sil[k] = dict(silhouette=float(silhouette_score(pcs, lab)), min_size=int(np.bincount(lab).min()))
    for k in K_RANGE:
        sil[k]["n_usable"] = int((np.bincount(labs[k]) >= min_size).sum())
    ok = [k for k in K_RANGE if sil[k]["n_usable"] >= 2]
    if name == "oyster":
        labels = _families(geno["ids"])
        rule = "pedigree: four F2 families in the EasyGeSe identifiers"
        k_sel = int(labels.max() + 1)
    else:
        k_sel = max(ok, key=lambda k: sil[k]["silhouette"])
        labels = labs[k_sel]
        rule = f"k-means on 10 PCs, k maximising mean silhouette (k in 2-10); groups < {min_size} never held out"
    Gs = standardized_relationship(G)
    stats = []
    for c in range(int(labels.max()) + 1):
        a = labels == c
        Gw = G[np.ix_(a, a)]
        na = int(a.sum())
        within = float((Gw.sum() - np.trace(Gw)) / max(na * (na - 1), 1))
        between = float(G[np.ix_(a, ~a)].mean())
        maxrel = float(Gs[np.ix_(a, ~a)].max(axis=1).mean())
        stats.append(dict(group=c, size=na, mean_G_within=within, mean_G_between=between,
                          mean_max_std_rel_outside=maxrel))
    sizes = np.bincount(labels)
    heldout = [int(c) for c in range(len(sizes)) if sizes[c] >= min_size]
    out = dict(dataset=name, rule=rule, k=k_sel, held_out_groups=heldout, min_size=min_size, silhouette=sil,
               labels=labels.tolist(), groups=stats)
    dump_json(out, path)
    out["labels"] = labels
    return out
