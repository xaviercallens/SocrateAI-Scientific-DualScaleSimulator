"""VF-J0.1, J0.2, J0.3 -- inputs, the frozen judge, timing. No real data vector is evaluated.

    python3 vacua_filter/controls/j0_inputs_judge_timing.py

Every check is paired with a control that must fail. Exit 0 only if all checks pass and all
controls fail as designed. Writes vacua_filter/journal/J0_1_2_3.json.
"""
import json
import pathlib
import resource
import sys
import tempfile
import time

import numpy as np

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from tools import inputs                      # noqa: E402
from judge import judge as J                  # noqa: E402
from calib.mocks import MockFactory           # noqa: E402

OUT = {"checks": [], "controls": []}


def check(name, ok, detail):
    OUT["checks"].append({"name": name, "passed": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name, "|", detail)


def control(name, failed_as_designed, detail):
    OUT["controls"].append({"name": name, "failed_as_designed": bool(failed_as_designed), "detail": detail})
    print(("CTRL-OK " if failed_as_designed else "CTRL-BROKEN ") + name, "|", detail)


# ---------------------------------------------------------------- J0.1 inputs
ok, rows = inputs.verify()
check("J0.1 five inputs match the manifest", ok, {r["path"].split("/")[-1]: r["status"] for r in rows})
cov_rel = "data/real2/dark_energy/Pantheon+SH0ES_STAT+SYS.cov"
src = inputs.ROOT / "data/real2/dark_energy/desi_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt"
with tempfile.TemporaryDirectory() as td:
    bad = pathlib.Path(td) / "altered.txt"
    b = bytearray(src.read_bytes())
    b[10] ^= 1                                                     # one bit of one byte
    bad.write_bytes(bytes(b))
    ok_bad, rows_bad = inputs.verify(override={"data/real2/dark_energy/desi_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt": bad})
    control("J0.1 a copy altered by one byte is rejected", not ok_bad, [r["status"] for r in rows_bad])
    ok_missing, rows_missing = inputs.verify(override={cov_rel: pathlib.Path(td) / "absent.cov"})
    control("J0.1 a missing input is a failure, not a skip", not ok_missing, [r["status"] for r in rows_missing])

# ---------------------------------------------------------------- J0.2 judge, without any data vector
X = J.load_core()
rec = json.loads((J.ROOT / J.PIN["x4_core.py"]["path"]).with_name("x4_camb_check.json").read_text())["table_implied_point"]
got = X.cmb_paper(rec["Omega_m"], rec["h"], rec["omega_b"])
dev = {k: abs(got[k] - rec["paper_formulas"][k]) / abs(rec["paper_formulas"][k]) for k in ("R", "lA", "zstar", "Or")}
check("J0.2 judge reproduces the recorded R, l_A, z*, Omega_r (relative 1e-10)", max(dev.values()) < 1e-10, dev)

with tempfile.TemporaryDirectory() as td:
    src_text = (J.ROOT / J.PIN["x4_core.py"]["path"]).read_text()
    assert src_text.count("0.0783") == 2                           # docstring + coefficient of z*
    alt = pathlib.Path(td) / "x4_core.py"
    alt.write_text(src_text.replace("g1 = 0.0783", "g1 = 0.0738"))
    try:
        J.load_core(alt)
        control("J0.2 an edited judge is refused by the pin", False, "loaded")
    except J.FrozenMismatch as e:
        control("J0.2 an edited judge is refused by the pin", True, str(e)[:90])
    ns = {}
    exec(compile(src_text.replace("g1 = 0.0783", "g1 = 0.0738").replace("pathlib.Path(__file__)", f"pathlib.Path({str(J.ROOT / J.PIN['x4_core.py']['path'])!r})"), "x4_core_altered", "exec"), ns)
    z_alt = ns["cmb_paper"](rec["Omega_m"], rec["h"], rec["omega_b"])["zstar"]
    rel = abs(z_alt - rec["paper_formulas"]["zstar"]) / rec["paper_formulas"]["zstar"]
    control("J0.2 the prose coefficient 0.0738 moves z* out of the 1e-10 tolerance", rel > 1e-10,
            {"zstar_altered": z_alt, "relative_shift": rel})

t0 = time.time()
jd = J.Judge(1580)
t_build = time.time() - t0
check("J0.2 real data vectors are blanked on construction",
      jd.data_kind == "none" and np.all(np.isnan(jd.L.bv)) and np.all(np.isnan(jd.L.smu)) and np.all(np.isnan(jd.X.CMB_D)),
      {"data_kind": jd.data_kind, "n_sn": int(jd.L.nsn), "n_bao": int(len(jd.L.bv))})
truth, chi2_rec = J.recorded_fit("lcdm", 1580)
try:
    jd.chi2(truth["Om"], truth["h"], truth["wb"])
    control("J0.2 chi2 refuses to run with no data vector installed", False, "ran")
except RuntimeError as e:
    control("J0.2 chi2 refuses to run with no data vector installed", True, str(e))
try:
    jd.set_real()
    control("J0.2 the real data vector cannot be installed without allow_real", False, "installed")
except PermissionError as e:
    control("J0.2 the real data vector cannot be installed without allow_real", True, str(e)[:70])

# predict() against the judge itself: data := prediction must give chi2 = 0
bao, mu0, cmb = jd.predict(truth["Om"], truth["h"], truth["wb"])
jd.set_mock(bao, mu0 + 43.05, cmb)
c0 = jd.chi2(truth["Om"], truth["h"], truth["wb"])
check("J0.2 predict() equals the judge's own model vector (chi2 = 0 at data := prediction)",
      c0["chi2"] < 1e-12 and abs(c0["sn_offset"] - 43.05) < 1e-9, {"chi2": c0["chi2"], "sn_offset": c0["sn_offset"]})
bao2 = bao.copy()
bao2[0] *= 1.0 + 1e-3
jd.set_mock(bao2, mu0 + 43.05, cmb)
c1 = jd.chi2(truth["Om"], truth["h"], truth["wb"])
control("J0.2 a 0.1 % shift of one BAO point is seen (chi2 > 0)", c1["chi2"] > 1e-6, {"chi2": c1["chi2"]})
bao_c, mu_c, cmb_c = jd.predict(0.3114756016180625, 0.6770871792429363, 0.022434570221233584, -0.8576736686923067, -0.5095790201555982)
jd.set_mock(bao_c, mu_c, cmb_c)
c2 = jd.chi2(0.3114756016180625, 0.6770871792429363, 0.022434570221233584, -0.8576736686923067, -0.5095790201555982)
check("J0.2 predict() also exact for a CPL point", c2["chi2"] < 1e-12, {"chi2": c2["chi2"]})

# ---------------------------------------------------------------- J0.3 timing, on one mock
mf = MockFactory(jd, truth, sn_offset=43.05)
mf.install(0)
n = 200
t0 = time.time()
for _ in range(n):
    jd.chi2(truth["Om"], truth["h"], truth["wb"])
t_eval = (time.time() - t0) / n
t0 = time.time()
for _ in range(n):
    jd.chi2(0.31, 0.68, 0.0224, -0.9, -0.3)
t_eval_cpl = (time.time() - t0) / n
jd.nfev = 0
t0 = time.time()
f_l = jd.fit_lcdm(truth)
t_lcdm, n_lcdm = time.time() - t0, jd.nfev
jd.nfev = 0
t0 = time.time()
f_s = jd.score_fit(-0.9, -0.3, f_l)
t_score, n_score = time.time() - t0, jd.nfev
jd.nfev = 0
t0 = time.time()
f_c, _ = jd.fit_cpl([{**f_l, "w0": -1.0, "wa": 0.0}])
t_cpl, n_cpl = time.time() - t0, jd.nfev
OUT["timing"] = {
    "build_judge_s": t_build, "chi2_eval_ms": 1e3 * t_eval, "chi2_eval_cpl_ms": 1e3 * t_eval_cpl,
    "fit_lcdm_s": t_lcdm, "fit_lcdm_nfev": n_lcdm, "score_fit_s": t_score, "score_fit_nfev": n_score,
    "fit_cpl_one_start_s": t_cpl, "fit_cpl_nfev": n_cpl,
    "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0,
    "mock0": {"chi2_at_truth": jd.chi2(truth["Om"], truth["h"], truth["wb"])["chi2"], "lcdm_fit": f_l,
              "score_at_(-0.9,-0.3)": f_l["chi2"] - f_s["chi2"], "cpl_fit": f_c, "cpl_improvement": f_l["chi2"] - f_c["chi2"]},
    "tolerance": 1e-7, "threads_note": "numpy default threading"}
print("TIMING", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in OUT["timing"].items() if k != "mock0"}))
print("MOCK0", json.dumps(OUT["timing"]["mock0"], default=float)[:600])

OUT["env"] = {"python": sys.version.split()[0], "numpy": np.__version__}
ok_all = all(c["passed"] for c in OUT["checks"]) and all(c["failed_as_designed"] for c in OUT["controls"])
OUT["verdict"] = "PASS" if ok_all else "FAIL"
(VF / "journal").mkdir(exist_ok=True)
(VF / "journal" / "J0_1_2_3.json").write_text(json.dumps(OUT, indent=1, default=float))
print("VERDICT:", OUT["verdict"], f"({len(OUT['checks'])} checks, {len(OUT['controls'])} controls)")
sys.exit(0 if ok_all else 1)
