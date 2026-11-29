"""VF-J0b, part 1 -- the exponential-quintessence solver and its projection on (w0, wa): controls and
the table lambda -> (w0, wa). Noise-free model vectors only; no real data vector, no mock noise.

    python3 vacua_filter/controls/j0b_quintessence.py

Writes journal/J0b_quintessence.json.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
try:
    os.nice(10)
except OSError:
    pass

import json          # noqa: E402
import pathlib       # noqa: E402
import sys           # noqa: E402
import time          # noqa: E402

import numpy as np   # noqa: E402

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from judge import judge as J                    # noqa: E402
from translate import quintessence as Q         # noqa: E402

OUT = {"checks": [], "controls": []}
LAMBDAS = [0.2, 0.4, 0.6, float(np.sqrt(2.0 / 3.0)), 1.0, 1.2, float(np.sqrt(2.0)), float(np.sqrt(8.0 / 3.0)), 2.0, float(np.sqrt(6.0))]


def check(name, ok, detail):
    OUT["checks"].append({"name": name, "passed": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name, "|", json.dumps(detail, default=float)[:260], flush=True)


def control(name, failed_as_designed, detail):
    OUT["controls"].append({"name": name, "failed_as_designed": bool(failed_as_designed), "detail": detail})
    print(("CTRL-OK " if failed_as_designed else "CTRL-BROKEN ") + name, "|", json.dumps(detail, default=float)[:260], flush=True)


ref, _ = J.recorded_fit("lcdm", 1580)
ref = {k: ref[k] for k in ("Om", "h", "wb")}
jd = J.Judge(1580)            # the scoring judge: never patched
jx = J.Judge(1580)            # reserved for exact-model vectors: its module's E2_fn is replaced
Or = jd.X.Or_paper(ref["Om"], ref["h"])
Ode = 1.0 - ref["Om"] - Or

# ---------------------------------------------------------------- solver
s = Q.solve(1.0, ref["Om"], Or)
check("solver: E(a=1) = 1, w >= -1 everywhere, field frozen early",
      abs(s["E2_today"] - 1.0) < 1e-9 and s["w"].min() >= -1.0 - 1e-12 and abs(s["w"][0] + 1.0) < 1e-9,
      {"E2_today_minus_1": s["E2_today"] - 1.0, "w_min": s["w"].min(), "w_initial_plus_1": s["w"][0] + 1.0, "w_today": s["w"][-1]})
k_thaw = 1.0 / np.sqrt(Ode) - (1.0 / Ode - 1.0) * np.arctanh(np.sqrt(Ode))
s03 = Q.solve(0.3, ref["Om"], Or)
approx = 0.3 ** 2 / 3.0 * k_thaw ** 2
check("solver: for small lambda, 1 + w today matches the slow-roll thawing formula within 5 %",
      abs((1.0 + s03["w"][-1]) / approx - 1.0) < 0.05, {"exact": 1.0 + s03["w"][-1], "formula": approx})

# ---------------------------------------------------------------- plumbing of the exact-model vector
X = jx.X
cpl_E2 = jd.X.E2_fn(ref["Om"], Or, -0.9, -0.3)
X.E2_fn = lambda Om_, Or_, w0=-1.0, wa=0.0: cpl_E2
b1, m1, c1 = jx.predict(ref["Om"], ref["h"], ref["wb"])
b0, m0, c0 = jd.predict(ref["Om"], ref["h"], ref["wb"], -0.9, -0.3)
dev = {"bao": float(np.max(np.abs(b1 / b0 - 1))), "sn": float(np.max(np.abs(m1 - m0))), "cmb": float(np.max(np.abs(c1 / c0 - 1)))}
check("plumbing: a CPL E^2 passed through the replaced E2_fn gives the judge's own CPL vector", max(dev.values()) < 1e-7, dev)
(v_small, _s) = Q.exact_vector(jx, 0.01, ref["Om"], ref["h"], ref["wb"])
jd.set_mock(v_small[0], v_small[1], v_small[2])
d_small = jd.chi2(ref["Om"], ref["h"], ref["wb"])["chi2"]
check("solver: lambda -> 0 gives the LambdaCDM vector (chi2 distance below 1e-4)", d_small < 1e-4, {"chi2_distance": d_small})

# ---------------------------------------------------------------- controls of the projection rule
step_E2 = lambda z: (ref["Om"] * (1 + np.asarray(z, float)) ** 3 + Or * (1 + np.asarray(z, float)) ** 4
                     + Ode * np.where(np.asarray(z, float) < 0.5, 1.15, 1.0))
X.E2_fn = lambda Om_, Or_, w0=-1.0, wa=0.0: step_E2
bs, ms, cs = jx.predict(ref["Om"], ref["h"], ref["wb"])
jd.set_mock(bs, ms, cs)
lc = jd.fit_lcdm(ref)
best, _ = jd.fit_cpl([{**{k: lc[k] for k in ref}, "w0": -1.0, "wa": 0.0}, {**ref, "w0": -0.8, "wa": -0.7}])
control("projection: a model the (w0, wa) form cannot mimic (a 15 % step in the dark-energy density) is REFUSED",
        best["chi2"] > Q.TOLERANCE, {"residual": best["chi2"], "tolerance": Q.TOLERANCE})
r_big = Q.project(jd, jx, 6.0, ref)
control("projection: a slope with no solution at the required density is REFUSED, not approximated",
        r_big["verdict"] == "REFUSED", {"verdict": r_big["verdict"], "reason": r_big.get("reason")})

# ---------------------------------------------------------------- the table lambda -> (w0, wa)
rows = []
for lam in LAMBDAS:
    t0 = time.time()
    r = Q.project(jd, jx, lam, ref)
    r["seconds"] = time.time() - t0
    rows.append(r)
    print("TABLE", json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items() if k in
                               ("lam", "verdict", "w0", "wa", "residual", "w_today_exact", "distance2_from_lcdm_asimov", "reason")}), flush=True)
OUT["table"] = rows
ok_rows = [r for r in rows if r["verdict"] == "OK"]
check("table: w0 increases with lambda and the distance from LambdaCDM grows with lambda (admitted rows)",
      all(a["w0"] < b["w0"] and a["distance2_from_lcdm_asimov"] < b["distance2_from_lcdm_asimov"] for a, b in zip(ok_rows, ok_rows[1:])),
      {"n_admitted": len(ok_rows), "n_refused": len(rows) - len(ok_rows)})

# sensitivity of the projection to the reference nuisance point
ref2 = {**ref, "Om": 0.31}
r_a = next(r for r in rows if abs(r["lam"] - 1.0) < 1e-12)
r_b = Q.project(jd, jx, 1.0, ref2)
OUT["reference_point_sensitivity"] = {"lam": 1.0, "Om_ref": ref["Om"], "Om_alt": 0.31,
                                      "w0": [r_a.get("w0"), r_b.get("w0")], "wa": [r_a.get("wa"), r_b.get("wa")]}
print("SENSITIVITY", json.dumps(OUT["reference_point_sensitivity"], default=float))

OUT["reference_nuisance_point"] = ref
ok_all = all(c["passed"] for c in OUT["checks"]) and all(c["failed_as_designed"] for c in OUT["controls"])
OUT["verdict"] = "PASS" if ok_all else "FAIL"
(VF / "journal" / "J0b_quintessence.json").write_text(json.dumps(OUT, indent=1, default=float))
print("VERDICT:", OUT["verdict"], f"({len(OUT['checks'])} checks, {len(OUT['controls'])} controls)")
sys.exit(0 if ok_all else 1)
