"""Layer C, version 0: the frozen judge.

The judge is audit/reverse_zero_r2/X4-bao-cmb-sn/x4_core.py. It is imported UNCHANGED, from where it
is, after its sha256 has been compared with the pin in PIN.json. (The work package said "copy"; a
copy would break the paths the file derives from its own location, so it is loaded in place.)

What this wrapper adds, and nothing else:
  * a data switch. The judge reads the real data vectors when it is built; they are blanked (NaN)
    at once, and only mock vectors can be installed unless the judge was built with
    allow_real=True. No code path of VF-J0 passes allow_real=True.
  * predict(): the model vector. It repeats three lines of the judge's chi2_full and is checked
    against the judge itself (data := prediction must give chi2 = 0; see controls/).
  * profile fits (fit_lcdm, score, fit_cpl) with the bounds, the omega_m guard and the
    w0 + wa < 0 convention of x4_bao_cmb_sn.py.

WHAT THIS DOES NOT DO: it does not change the likelihood, its constants, its SN cut or its
sound-horizon table. Scope: late-time dark energy in the (w0, wa) form; the sound-horizon table
assumes a LambdaCDM early universe with N_eff = 3.046.
"""
import hashlib
import importlib.util
import json
import pathlib

import numpy as np
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PIN = json.loads((HERE / "PIN.json").read_text())

# bounds and guards of audit/reverse_zero_r2/X4-bao-cmb-sn/x4_bao_cmb_sn.py (BOUNDS, make_obj)
BOUNDS = {"Om": (0.15, 0.55), "h": (0.55, 0.85), "wb": (0.019, 0.027), "w0": (-2.5, 0.5), "wa": (-4.0, 2.0)}
WM_TABLE = (0.0405, 0.419)
PENALTY = 1e6


class FrozenMismatch(RuntimeError):
    """A frozen file does not have its pinned hash."""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_pin(name, path=None):
    path = pathlib.Path(path) if path else ROOT / PIN[name]["path"]
    got = sha256(path)
    if got != PIN[name]["sha256"]:
        raise FrozenMismatch(f"{name}: sha256 {got} differs from the pin {PIN[name]['sha256']}")
    return path


def load_core(path=None):
    """Import the judge's source unchanged, after the hash check. Each call gives a fresh module."""
    path = check_pin("x4_core.py", path)
    check_pin("camb_rd_table.npz")
    spec = importlib.util.spec_from_file_location("x4_core_pinned", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def recorded_fit(model="lcdm", cut=1580):
    """Best-fit parameters and chi2 recorded by test X4 (a record; nothing is refitted here)."""
    path = check_pin("x4_results.json")
    m = json.loads(path.read_text())["fits"][str(cut)]["models"][model]
    return dict(m["params"]), float(m["chi2"])


class Judge:
    def __init__(self, cut=1580, allow_real=False):
        self.X = load_core()
        self.L = self.X.Likelihood(cut)
        self.cut = cut
        self.nfev = 0
        self._real = (self.L.bv.copy(), self.L.smu.copy(), self.X.CMB_D.copy()) if allow_real else None
        self._blank()

    # ------------------------------------------------------------------ data switch
    def _blank(self):
        self.L.bv = np.full(self.L.bv.shape, np.nan)
        self.L.smu = np.full(self.L.smu.shape, np.nan)
        self.X.CMB_D = np.full(3, np.nan)
        self.data_kind = "none"

    def set_mock(self, bao, sn, cmb):
        bao, sn, cmb = (np.asarray(v, dtype=float) for v in (bao, sn, cmb))
        assert bao.shape == self.L.bv.shape and sn.shape == self.L.smu.shape and cmb.shape == (3,)
        assert np.all(np.isfinite(bao)) and np.all(np.isfinite(sn)) and np.all(np.isfinite(cmb))
        self.L.bv, self.L.smu, self.X.CMB_D = bao.copy(), sn.copy(), cmb.copy()
        self.data_kind = "mock"

    def set_real(self):
        if self._real is None:
            raise PermissionError("real data vectors are not available: the judge was not built with allow_real=True")
        self.L.bv, self.L.smu, self.X.CMB_D = (v.copy() for v in self._real)
        self.data_kind = "real"

    # ------------------------------------------------------------------ likelihood
    def chi2(self, Om, h, wb, w0=-1.0, wa=0.0):
        """The judge's chi2_full, unchanged; refuses to run before a data vector is installed."""
        if self.data_kind == "none":
            raise RuntimeError("no data vector installed")
        self.nfev += 1
        return self.L.chi2_full(Om, h, wb, w0, wa, cmb_mode="paper")

    def predict(self, Om, h, wb, w0=-1.0, wa=0.0):
        """Model vector (BAO 13, SN distance moduli without offset, CMB 3). Needs no data vector."""
        X, L = self.X, self.L
        Or = X.Or_paper(Om, h)
        E = np.sqrt(X.E2_fn(Om, Or, w0, wa)(X.ZG))
        base, mu0 = L._bao_sn_geometry(E)
        c = X.cmb_paper(Om, h, wb, w0, wa)
        rd = X.rd_camb_interp(wb, Om * h ** 2)
        return base * (X.C / (100.0 * h)) / rd, mu0, np.array([c["R"], c["lA"], wb])

    # ------------------------------------------------------------------ fits
    def _objective(self, names, fixed):
        def obj(p):
            d = dict(fixed)
            d.update(zip(names, p))
            if d["w0"] + d["wa"] >= 0:                       # convention of x4_bao_cmb_sn.py
                return PENALTY + 1e4 * (d["w0"] + d["wa"])
            wm = d["Om"] * d["h"] ** 2
            if not (WM_TABLE[0] <= wm <= WM_TABLE[1]):       # inside the sound-horizon table
                return PENALTY
            return self.chi2(d["Om"], d["h"], d["wb"], d["w0"], d["wa"])["chi2"]
        return obj

    def _nm(self, names, fixed, x0, tol, maxfev):
        obj = self._objective(names, fixed)
        bnds = [BOUNDS[n] for n in names]
        opt = dict(xatol=tol, fatol=tol, maxfev=maxfev, maxiter=maxfev, adaptive=True)
        r = minimize(obj, np.asarray(x0, dtype=float), method="Nelder-Mead", bounds=bnds, options=opt)
        r = minimize(obj, r.x, method="Nelder-Mead", bounds=bnds, options=opt)   # restart, as X4 does
        out = dict(fixed)
        out.update(zip(names, (float(v) for v in r.x)))
        out["chi2"] = float(r.fun)
        return out

    def fit_lcdm(self, x0, tol=1e-7, maxfev=2500):
        return self._nm(["Om", "h", "wb"], {"w0": -1.0, "wa": 0.0}, [x0["Om"], x0["h"], x0["wb"]], tol, maxfev)

    def score_fit(self, w0, wa, x0, tol=1e-7, maxfev=2500):
        """Profile (Om, h, wb) at a fixed pair (w0, wa): what a candidate of Layer T is judged by."""
        return self._nm(["Om", "h", "wb"], {"w0": float(w0), "wa": float(wa)}, [x0["Om"], x0["h"], x0["wb"]], tol, maxfev)

    def fit_cpl(self, starts, tol=1e-7, maxfev=4000):
        """Free (Om, h, wb, w0, wa); best of the given starts (each a dict with the five names)."""
        names = ["Om", "h", "wb", "w0", "wa"]
        runs = [self._nm(names, {}, [s[n] for n in names], tol, maxfev) for s in starts]
        best = min(runs, key=lambda r: r["chi2"])
        return best, runs
