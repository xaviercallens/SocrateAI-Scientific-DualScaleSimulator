"""VF-J0.5 and J0.7 -- the Delta-BIC module and the identifiability gate, with their controls.

    python3 vacua_filter/controls/j0_bic_identifiability.py

Uses recorded chi2 values only (test X4); evaluates no likelihood. Writes journal/J0_5_7.json.
"""
import json
import math
import pathlib
import sys

import numpy as np

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from judge import judge as J                    # noqa: E402
from calib import bic, identifiability as I     # noqa: E402

OUT = {"checks": [], "controls": []}


def check(name, ok, detail):
    OUT["checks"].append({"name": name, "passed": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name, "|", detail)


def control(name, failed_as_designed, detail):
    OUT["controls"].append({"name": name, "failed_as_designed": bool(failed_as_designed), "detail": detail})
    print(("CTRL-OK " if failed_as_designed else "CTRL-BROKEN ") + name, "|", detail)


# ---------------------------------------------------------------- J0.5
_, c_l = J.recorded_fit("lcdm", 1580)
_, c_c = J.recorded_fit("cpl", 1580)
_, c_m = J.recorded_fit("m0", 1580)
n = bic.n_data()
cpl = {**bic.LCDM_PARAMETERS, "w0": "fitted", "wa": "fitted"}
d_cpl = bic.delta_bic(c_c, c_l, cpl)
check("J0.5 n = 1596 and Delta BIC(CPL) = +7.752 from the recorded chi2 values",
      n == 1596 and abs(d_cpl - 7.752) < 5e-4, {"n": n, "ln_n": math.log(n), "dchi2": c_c - c_l, "delta_bic": d_cpl})
geo = {**bic.LCDM_PARAMETERS, "w0": "derived_from_geometry", "wa": "derived_from_geometry"}
check("J0.5 a candidate with (w0, wa) derived from geometry pays nothing: S = chi2(LCDM) - chi2(candidate)",
      abs(bic.score(c_c, c_l, geo) - (c_l - c_c)) < 1e-12, {"S_at_the_CPL_best_fit_point": bic.score(c_c, c_l, geo)})
useless = {**geo, "extra": "fitted"}
control("J0.5 a useless fitted parameter lowers S by ln n",
        abs((bic.score(c_c, c_l, geo) - bic.score(c_c, c_l, useless)) - math.log(n)) < 1e-12, {"drop": bic.score(c_c, c_l, geo) - bic.score(c_c, c_l, useless)})
m0_naive = {"h": "fitted", "wb": "fitted", "sn_offset": "fitted", "Omega_Lambda": "fixed_by_convention"}
m0_rule = {"h": "fitted", "wb": "fitted", "sn_offset": "fitted", "Omega_Lambda": "imported_from_data"}
s_naive, s_rule = bic.score(c_m, c_l, m0_naive), bic.score(c_m, c_l, m0_rule)
control("J0.5 an imported constant is charged: M0 scores +2.70 if uncounted, -4.675 under the rule",
        abs(s_naive - 2.700) < 5e-3 and abs(s_rule + (c_m - c_l)) < 1e-12 and s_rule < 0, {"uncounted": s_naive, "rule": s_rule})
try:
    bic.count({"x": "free"})
    control("J0.5 an unknown parameter status is refused", False, "accepted")
except ValueError as e:
    control("J0.5 an unknown parameter status is refused", True, str(e))

# ---------------------------------------------------------------- J0.7 (toy scores; no likelihood)
rng = np.random.default_rng(7)
G, H = 12, 6
F = np.array([[40.0, 9.0], [9.0, 3.0]])                     # toy curvature of a score in (w0, wa)


def toy_score(w0, wa):
    d = np.array([w0 + 1.0, wa])
    return -float(d @ F @ d)


g_w0 = -1.0 + 0.3 * rng.uniform(-1, 1, G)                   # what a geometry-dependent Layer T would emit
h_wa = 0.4 * rng.uniform(-1, 1, H)
S_geo = np.array([[toy_score(g_w0[g], 0.2 * h_wa[h]) for h in range(H)] for g in range(G)])
S_const = np.full((G, H), toy_score(-0.9, -0.3))
S_hyp = np.array([[toy_score(-1.0, h_wa[h]) for h in range(H)] for g in range(G)])
S_noise = S_hyp + 0.5 * rng.standard_normal((G, H))        # hypotheses plus noise unrelated to geometry
MIN_SHARE = 0.5
r_geo, r_const, r_hyp, r_noise = (I.gate(S, MIN_SHARE, seed=11) for S in (S_geo, S_const, S_hyp, S_noise))
check("J0.7 a Layer T map that depends on the geometry passes", r_geo["verdict"] == "PASS", r_geo)
control("J0.7 a constant map fails", r_const["verdict"] == "FAIL", r_const)
control("J0.7 a map that depends on the hypotheses only fails", r_hyp["verdict"] == "FAIL", r_hyp)
control("J0.7 hypotheses plus noise unrelated to geometry fails", r_noise["verdict"] == "FAIL", r_noise)
control("J0.7 a single hypothesis draw is refused, not scored", I.gate(S_geo[:, :1], MIN_SHARE)["verdict"] == "REFUSED", I.gate(S_geo[:, :1], MIN_SHARE))
perm = np.array([S_geo[rng.permutation(G), j] for j in range(H)]).T
r_perm = I.gate(perm, MIN_SHARE, seed=11)
control("J0.7 the passing map, with its geometry labels scrambled column by column, fails", r_perm["verdict"] == "FAIL", r_perm)

ok_all = all(c["passed"] for c in OUT["checks"]) and all(c["failed_as_designed"] for c in OUT["controls"])
OUT["verdict"] = "PASS" if ok_all else "FAIL"
OUT["note"] = "J0.7 uses a toy quadratic score; min_share = 0.5 is a placeholder, the registered value is the owner's"
(VF / "journal").mkdir(exist_ok=True)
(VF / "journal" / "J0_5_7.json").write_text(json.dumps(OUT, indent=1, default=float))
print("VERDICT:", OUT["verdict"], f"({len(OUT['checks'])} checks, {len(OUT['controls'])} controls)")
sys.exit(0 if ok_all else 1)
