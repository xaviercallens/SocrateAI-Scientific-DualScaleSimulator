"""Gate VF-I: does the score depend on the certified geometry, or only on Layer T's hypotheses?

Input: a score matrix S[g, h] -- rows are geometries (the certified discrete data of a candidate),
columns are hypothesis draws of Layer T (the uncertified fields). At least two columns are needed,
which is also what gate VF-R asks for.

Two numbers:
  geometry_share = Var_g( mean_h S ) / Var_total     share of the score's variance carried by geometry
  p_value        = permutation test of the row effect: entries are permuted WITHIN each column, which
                   keeps every hypothesis effect and destroys any geometry effect.

Verdict PASS iff geometry_share >= min_share and p_value <= alpha. A score that does not vary at
all, or varies only with the hypotheses, FAILS: the ranking would then be a property of Layer T.

The specification's wording ("permute the geometry labels, the score distribution changes") is not
used as such: permuting labels alone leaves the multiset of scores unchanged. This is the two-way
layout that makes the same question answerable.
"""
import numpy as np


def geometry_share(S):
    S = np.asarray(S, dtype=float)
    total = S.var()
    if total <= 0.0:
        return 0.0
    return float(S.mean(axis=1).var() / total)


def permutation_pvalue(S, n_perm=999, seed=0):
    S = np.asarray(S, dtype=float)
    rng = np.random.default_rng(seed)
    obs = S.mean(axis=1).var()
    hits = 0
    for _ in range(n_perm):
        P = np.column_stack([rng.permutation(S[:, j]) for j in range(S.shape[1])])
        if P.mean(axis=1).var() >= obs * (1.0 - 1e-12):
            hits += 1
    return (1 + hits) / (n_perm + 1)


def gate(S, min_share, alpha=0.01, n_perm=999, seed=0):
    S = np.asarray(S, dtype=float)
    if S.ndim != 2 or S.shape[1] < 2 or S.shape[0] < 2:
        return {"verdict": "REFUSED", "reason": "needs at least 2 geometries and 2 hypothesis draws", "shape": list(S.shape)}
    share = geometry_share(S)
    p = permutation_pvalue(S, n_perm, seed)
    ok = share >= min_share and p <= alpha
    return {"verdict": "PASS" if ok else "FAIL", "geometry_share": share, "p_value": p,
            "min_share": min_share, "alpha": alpha, "n_perm": n_perm, "seed": seed, "shape": list(S.shape)}
