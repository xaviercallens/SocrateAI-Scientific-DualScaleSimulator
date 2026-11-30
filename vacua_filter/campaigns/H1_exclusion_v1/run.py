"""Campaign H1-exclusion-v1: the registered run. THIS SCRIPT LOADS THE REAL DATA VECTOR.

Run only after REGISTRATION.md, candidates.json and this file are committed and pushed.

    python3 vacua_filter/campaigns/H1_exclusion_v1/run.py

Order (REGISTRATION.md section 3): guards -> regression against test X4 -> reference fits ->
candidates -> consistency rows. Any failed guard or regression stops the run before a candidate is
evaluated. Writes RESULT.json next to this file.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
try:
    os.nice(10)
except OSError:
    pass

import hashlib       # noqa: E402
import json          # noqa: E402
import pathlib       # noqa: E402
import subprocess    # noqa: E402
import sys           # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
VF = HERE.parents[1]
ROOT = VF.parent
sys.path.insert(0, str(VF))
from judge import judge as J                    # noqa: E402
from tools import check_frozen, inputs          # noqa: E402

E_DISFAVOURED_99 = 10.38      # upper end of the interval of the 99 % null quantile (VF-J0)
S_DENSE_99 = 9.33             # 99 % null quantile of the best score of a dense family (VF-J0)
REGRESSION_TOL = 1e-4
START_TOL = 1e-3
OUT = {"campaign": "H1-exclusion-v1", "stopped": None}


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, text=True)


def stop(reason):
    OUT["stopped"] = reason
    (HERE / "RESULT.json").write_text(json.dumps(OUT, indent=1, default=float) + "\n")
    print("STOPPED:", reason)
    sys.exit(1)


# ---------------------------------------------------------------- 1. guards
check_frozen.guard()
ok_in, rows_in = inputs.verify()
if not ok_in:
    stop("input hashes: " + str([r for r in rows_in if r["status"] != "OK"]))
head = git("rev-parse", "HEAD").stdout.strip()
for rel in ("vacua_filter/campaigns/H1_exclusion_v1/REGISTRATION.md", "vacua_filter/campaigns/H1_exclusion_v1/candidates.json",
            "vacua_filter/campaigns/H1_exclusion_v1/run.py", "vacua_filter/FROZEN.json"):
    blob = subprocess.run(["git", "-C", str(ROOT), "show", f"HEAD:{rel}"], capture_output=True)      # bytes, not text
    if blob.returncode != 0 or hashlib.sha256(blob.stdout).hexdigest() != hashlib.sha256((ROOT / rel).read_bytes()).hexdigest():
        stop(f"{rel} is not the committed version: the registration must be committed before the run")
pushed = git("branch", "-r", "--contains", head).stdout.strip()
if not pushed:
    stop("the registration commit is not on any remote branch: push before the run")
OUT["registration_commit"] = head
OUT["remote_branches_containing_it"] = pushed.split()
cands = json.loads((HERE / "candidates.json").read_text())["candidates"]


def run_cut(cut, with_verdicts):
    res = {"cut": cut}
    jd = J.Judge(cut, allow_real=True)
    jd.set_real()
    # ------------------------------------------------------------ 2. regression against test X4
    p_l, c_l_rec = J.recorded_fit("lcdm", cut)
    p_c, c_c_rec = J.recorded_fit("cpl", cut)
    c_l_at = jd.chi2(p_l["Om"], p_l["h"], p_l["wb"])["chi2"]
    c_c_at = jd.chi2(p_c["Om"], p_c["h"], p_c["wb"], p_c["w0"], p_c["wa"])["chi2"]
    res["regression"] = {"lcdm": {"recorded": c_l_rec, "evaluated": c_l_at}, "cpl": {"recorded": c_c_rec, "evaluated": c_c_at}}
    if abs(c_l_at - c_l_rec) > REGRESSION_TOL or abs(c_c_at - c_c_rec) > REGRESSION_TOL:
        OUT.setdefault("cuts", {})[str(cut)] = res
        stop(f"regression against test X4 failed on cut {cut}: {res['regression']}")
    # ------------------------------------------------------------ 3. reference fits
    nl = {k: p_l[k] for k in ("Om", "h", "wb")}
    nc = {k: p_c[k] for k in ("Om", "h", "wb")}
    f_l = jd.fit_lcdm(nl)
    f_c, runs_c = jd.fit_cpl([dict(p_c), {**nl, "w0": -1.0, "wa": 0.0}])
    chi2_l = min(f_l["chi2"], c_l_at)
    chi2_c = min(f_c["chi2"], c_c_at)
    res["reference"] = {"chi2_lcdm": chi2_l, "chi2_cpl": chi2_c, "improvement": chi2_l - chi2_c,
                        "lcdm_fit": f_l, "cpl_fit": f_c, "cpl_chi2_by_start": [r["chi2"] for r in runs_c],
                        "found_below_recorded": {"lcdm": bool(f_l["chi2"] < c_l_rec - 1e-3), "cpl": bool(f_c["chi2"] < c_c_rec - 1e-3)}}

    def score(w0, wa):
        a = jd.score_fit(w0, wa, nl)
        b = jd.score_fit(w0, wa, nc)
        best = min((a, b), key=lambda r: r["chi2"])
        bounds = [k for k in ("Om", "h", "wb") if min(abs(best[k] - J.BOUNDS[k][0]), abs(best[k] - J.BOUNDS[k][1])) < 1e-6]
        return {"chi2": best["chi2"], "nuisance": {k: best[k] for k in ("Om", "h", "wb")}, "chi2_by_start": [a["chi2"], b["chi2"]],
                "converged": bool(abs(a["chi2"] - b["chi2"]) < START_TOL), "nuisance_at_bound": bounds,
                "E": best["chi2"] - chi2_c, "S": chi2_l - best["chi2"]}

    # ------------------------------------------------------------ 5. consistency rows (not candidates)
    r_l = score(-1.0, 0.0)
    r_c = score(p_c["w0"], p_c["wa"])
    res["consistency"] = {"lcdm_point": r_l, "recorded_cpl_point": r_c,
                          "ok": bool(abs(r_l["S"]) < 1e-3 and abs(r_l["E"] - (chi2_l - chi2_c)) < 1e-3 and r_c["E"] < 1e-3)}
    if not res["consistency"]["ok"]:
        OUT.setdefault("cuts", {})[str(cut)] = res
        stop(f"consistency rows failed on cut {cut}")
    # ------------------------------------------------------------ 4. candidates
    rows = []
    for c in cands:
        row = {"label": c["label"], "lam": c["lam"], "caveated": c["caveated"]}
        if c["verdict"] != "OK":
            row.update({"verdict": "REFUSED (not evaluated)", "reason": c["reason"]})
        else:
            s = score(c["w0"], c["wa"])
            row.update({"w0": c["w0"], "wa": c["wa"], **s})
            if not with_verdicts:
                row["verdict"] = "disclosed variant: no verdict"
            elif not s["converged"]:
                row["verdict"] = "NON-CONVERGED: no verdict"
            else:
                row["verdict"] = "disfavoured at 99 %" if s["E"] > E_DISFAVOURED_99 else "not disfavoured at 99 %"
                row["above_dense_99_threshold"] = bool(s["S"] > S_DENSE_99)
        rows.append(row)
        print(cut, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items() if k in ("lam", "E", "S", "verdict", "converged")}), flush=True)
    res["candidates"] = rows
    return res


OUT["cuts"] = {}
OUT["cuts"]["1580"] = run_cut(1580, with_verdicts=True)
OUT["cuts"]["1590"] = run_cut(1590, with_verdicts=False)
OUT["thresholds"] = {"E_disfavoured_99": E_DISFAVOURED_99, "S_dense_99": S_DENSE_99}
OUT["gates"] = {"VF-F": "not applicable: no geometric datum enters hypothesis set H1",
                "VF-D": "INCONCLUSIVE: the coupling of the rolling modulus to matter is unspecified",
                "VF-P": "flag: no statement on moduli stabilisation", "VF-I": "not applicable: the slope does not depend on the candidate",
                "VF-R": "one hypothesis set run (H1); H2 not run"}
(HERE / "RESULT.json").write_text(json.dumps(OUT, indent=1, default=float) + "\n")
print("DONE: RESULT.json written")
