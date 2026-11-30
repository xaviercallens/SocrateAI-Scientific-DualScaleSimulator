"""VF-J0.4 / J0.6 -- null campaign on mocks. No real data vector is evaluated.

For each LambdaCDM mock i (drawn from the real covariances around the recorded X4 LambdaCDM fit):
  chi2 at the truth; a LambdaCDM fit (Om, h, wb); a CPL fit (Om, h, wb, w0, wa) from two starts.
The CPL improvement  chi2_min(LCDM) - chi2_min(CPL)  is the best score S any candidate that outputs
a fixed pair (w0, wa) can reach on that mock: it is what a DENSE candidate family would return.

    python3 vacua_filter/controls/j0_null_campaign.py --n 1000 --workers 4
    python3 vacua_filter/controls/j0_null_campaign.py --n 60 --workers 4 --extra    (cross-check: 3 more starts + Powell)

Resumable: results are appended to journal/null_campaign/part_<worker>[_extra].jsonl; mocks already
present are skipped. Seeds: mock i uses default_rng([20261129, i]) (calib/mocks.py).
Each worker is one process with one BLAS thread, at nice 10.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import argparse          # noqa: E402
import json              # noqa: E402
import multiprocessing   # noqa: E402
import pathlib           # noqa: E402
import sys               # noqa: E402
import time              # noqa: E402

import numpy as np       # noqa: E402
from scipy.optimize import minimize  # noqa: E402

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
OUTDIR = VF / "journal" / "null_campaign"
SN_OFFSET = 43.05088131604704        # recorded SN offset of the X4 LambdaCDM fit; profiled away, any constant works
START_B = {"w0": -0.8, "wa": -0.7}
EXTRA_STARTS = [{"w0": -1.3, "wa": 0.8}, {"w0": -0.5, "wa": -1.5}, {"w0": -1.0, "wa": -0.5}]


def point_worker(args):
    """Score ONE fixed pair (w0, wa) on every mock already fitted by the main run: the null
    distribution of S for a family that contains a single candidate."""
    w, nworkers, n, w0, wa, tag = args
    try:
        os.nice(10)
    except OSError:
        pass
    from judge import judge as J
    from calib.mocks import MockFactory
    jd = J.Judge(1580)
    truth, _ = J.recorded_fit("lcdm", 1580)
    mf = MockFactory(jd, truth, sn_offset=SN_OFFSET)
    main = {}
    for p in OUTDIR.glob("part_?.jsonl"):
        for line in p.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                main[r["i"]] = r
    path = OUTDIR / f"point_{tag}_{w}.jsonl"
    done = set()
    if path.exists():
        done = {json.loads(l)["i"] for l in path.read_text().splitlines() if l.strip()}
    with open(path, "a") as f:
        for i in range(w, n, nworkers):
            if i in done or i not in main:
                continue
            mf.install(i)
            lc = main[i]["lcdm"]
            fit = jd.score_fit(w0, wa, lc)
            f.write(json.dumps({"i": i, "w0": w0, "wa": wa, "chi2_point": fit["chi2"], "S": lc["chi2"] - fit["chi2"]}) + "\n")
            f.flush()
    return w


def worker(args):
    w, nworkers, n, extra = args
    try:
        os.nice(10)
    except OSError:
        pass
    from judge import judge as J
    from calib.mocks import MockFactory
    jd = J.Judge(1580)
    truth, _ = J.recorded_fit("lcdm", 1580)
    mf = MockFactory(jd, truth, sn_offset=SN_OFFSET)
    path = OUTDIR / (f"part_{w}_extra.jsonl" if extra else f"part_{w}.jsonl")
    done = set()
    if path.exists():
        done = {json.loads(l)["i"] for l in path.read_text().splitlines() if l.strip()}
    with open(path, "a") as f:
        for i in range(w, n, nworkers):
            if i in done:
                continue
            t0 = time.time()
            mf.install(i)
            c_truth = jd.chi2(truth["Om"], truth["h"], truth["wb"])["chi2"]
            lc = jd.fit_lcdm(truth)
            base = {k: lc[k] for k in ("Om", "h", "wb")}
            starts = [{**base, "w0": -1.0, "wa": 0.0}, {**base, **START_B}]
            rec = {"i": i, "chi2_truth": c_truth, "lcdm": lc}
            if not extra:
                best, runs = jd.fit_cpl(starts)
                rec.update({"cpl": best, "cpl_chi2_by_start": [r["chi2"] for r in runs]})
            else:
                best, runs = jd.fit_cpl(starts + [{**base, **s} for s in EXTRA_STARTS])
                names = ["Om", "h", "wb", "w0", "wa"]
                obj = jd._objective(names, {})
                pw = minimize(obj, [starts[0][k] for k in names], method="Powell",
                              bounds=[J.BOUNDS[k] for k in names], options=dict(xtol=1e-8, ftol=1e-10, maxfev=20000))
                rec.update({"cpl": best, "cpl_chi2_by_start": [r["chi2"] for r in runs], "cpl_chi2_powell": float(pw.fun),
                            "powell_x": [float(v) for v in pw.x]})
            rec["seconds"] = time.time() - t0
            f.write(json.dumps(rec) + "\n")
            f.flush()
    return w


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--extra", action="store_true")
    ap.add_argument("--point", nargs=2, type=float, metavar=("W0", "WA"), help="score one fixed (w0, wa) on the mocks of the main run")
    ap.add_argument("--tag", default="point")
    a = ap.parse_args()
    assert 1 <= a.workers <= 4, "at most 4 of the machine's 8 cores"
    OUTDIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with multiprocessing.Pool(a.workers) as pool:
        if a.point:
            pool.map(point_worker, [(w, a.workers, a.n, a.point[0], a.point[1], a.tag) for w in range(a.workers)])
        else:
            pool.map(worker, [(w, a.workers, a.n, a.extra) for w in range(a.workers)])
    print("done", a.n, "mocks", "point " + a.tag if a.point else ("extra" if a.extra else ""), round(time.time() - t0, 1), "s")
