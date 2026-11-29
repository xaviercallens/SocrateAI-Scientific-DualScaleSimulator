"""Mock data vectors for the joint combination (13 BAO + N_SN supernovae + 3 CMB numbers).

Drawn from the REAL covariances around a model vector of the judge. The judge stores inverse
covariances P; with P = L L^T (Cholesky), x = L^-T z has covariance P^-1 for z standard normal, so
no covariance is re-inverted here.

Seeds: mock i of a run uses numpy.random.default_rng([base_seed, i]).
"""
import numpy as np
from scipy.linalg import cholesky, solve_triangular


def _chol_precision(P):
    P = np.asarray(P, dtype=float)
    return cholesky(0.5 * (P + P.T), lower=True)


class MockFactory:
    def __init__(self, judge, truth, sn_offset=0.0, base_seed=20261129):
        self.judge = judge
        self.truth = dict(truth)
        bao, mu0, cmb = judge.predict(truth["Om"], truth["h"], truth["wb"], truth.get("w0", -1.0), truth.get("wa", 0.0))
        self.mean = (bao, mu0 + sn_offset, cmb)
        self.Lb = _chol_precision(judge.L.BCinv)
        self.Ls = _chol_precision(judge.L.SCinv)
        self.Lc = _chol_precision(judge.X.CMB_INVC)
        self.base_seed = base_seed
        self.n = (len(bao), len(mu0), 3)

    def draw(self, i, scale=1.0):
        """Mock number i. `scale` multiplies the noise (scale != 1 is the negative control)."""
        rng = np.random.default_rng([self.base_seed, int(i)])
        zb, zs, zc = (rng.standard_normal(k) for k in self.n)
        noise = (solve_triangular(self.Lb.T, zb, lower=False),
                 solve_triangular(self.Ls.T, zs, lower=False),
                 solve_triangular(self.Lc.T, zc, lower=False))
        return tuple(m + scale * e for m, e in zip(self.mean, noise))

    def install(self, i, scale=1.0):
        self.judge.set_mock(*self.draw(i, scale))
