"""VF-J0.4 and J0.6 -- analysis of the null campaign (journal/null_campaign/part_*.jsonl).

    python3 vacua_filter/controls/j0_analyse_null.py [--min-mocks 500]

J0.4  mocks are statistically what they should be:
        chi2 at the truth ~ chi2(1595)   (13 + 1580 + 3 data, one profiled SN offset)
        chi2(truth) - chi2_min(LCDM) ~ chi2(3)   (three fitted parameters; Wilks)
        LCDM fits unbiased (pull of the mean below 3 for Om, h, wb)
      control: mocks drawn with the noise scaled by 1.05 must FAIL the first test.
J0.6  the ceiling check: distribution of D = chi2_min(LCDM) - chi2_min(CPL), the best score any
      candidate with a fixed (w0, wa) can reach on a mock, against chi2(2); quantiles with bootstrap
      intervals; where the real-data value 6.999 (a record of test X4) falls.
Writes journal/J0_4_6.json. No real data vector is evaluated.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import json          # noqa: E402
import pathlib       # noqa: E402
import sys           # noqa: E402

import numpy as np   # noqa: E402
from scipy import stats  # noqa: E402

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from judge import judge as J              # noqa: E402
from calib.mocks import MockFactory       # noqa: E402

DIR = VF / "journal" / "null_campaign"
MIN = int(sys.argv[sys.argv.index("--min-mocks") + 1]) if "--min-mocks" in sys.argv else 500
DOF_TRUTH = 13 + 1580 + 3 - 1
OUT = {"checks": [], "controls": []}


def check(name, ok, detail):
    OUT["checks"].append({"name": name, "passed": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name, "|", json.dumps(detail, default=float)[:300])


def control(name, failed_as_designed, detail):
    OUT["controls"].append({"name": name, "failed_as_designed": bool(failed_as_designed), "detail": detail})
    print(("CTRL-OK " if failed_as_designed else "CTRL-BROKEN ") + name, "|", json.dumps(detail, default=float)[:300])


def load(extra):
    recs = {}
    for f in sorted(DIR.glob("part_*.jsonl")):
        if f.stem.endswith("_extra") != extra:
            continue
        for line in f.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                recs[r["i"]] = r
    return [recs[i] for i in sorted(recs)]


def boot_quantiles(x, qs, n_boot=4000, seed=20261129):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(n_boot, len(x)))
    b = np.quantile(x[idx], qs, axis=1)
    return {str(q): {"estimate": float(np.quantile(x, q)), "ci95": [float(np.quantile(b[j], 0.025)), float(np.quantile(b[j], 0.975))],
                     "chi2_2dof": float(stats.chi2.ppf(q, 2))} for j, q in enumerate(qs)}


recs = load(False)
N = len(recs)
print("mocks:", N)
if N < MIN:
    print(f"REFUSED: {N} mocks, at least {MIN} needed")
    sys.exit(2)
truth, _ = J.recorded_fit("lcdm", 1580)
_, chi2_l_real = J.recorded_fit("lcdm", 1580)
_, chi2_c_real = J.recorded_fit("cpl", 1580)
CEILING = chi2_l_real - chi2_c_real
c_t = np.array([r["chi2_truth"] for r in recs])
c_l = np.array([r["lcdm"]["chi2"] for r in recs])
c_c = np.array([r["cpl"]["chi2"] for r in recs])
D = c_l - c_c

# ---------------------------------------------------------------- J0.4
ks_t = stats.kstest(c_t, "chi2", args=(DOF_TRUTH,))
check("J0.4 chi2 at the truth follows chi2(1595)", ks_t.pvalue > 0.01, {"ks_p": ks_t.pvalue, "mean": c_t.mean(), "expected_mean": DOF_TRUTH})
w = c_t - c_l
ks_w = stats.kstest(w, "chi2", args=(3,))
check("J0.4 chi2(truth) - chi2_min(LCDM) follows chi2(3)", ks_w.pvalue > 0.01 and w.min() > -1e-6, {"ks_p": ks_w.pvalue, "mean": w.mean(), "min": w.min()})
pulls = {}
for k in ("Om", "h", "wb"):
    v = np.array([r["lcdm"][k] for r in recs])
    pulls[k] = {"bias_in_standard_errors": float((v.mean() - truth[k]) / (v.std(ddof=1) / np.sqrt(N))), "scatter": float(v.std(ddof=1))}
check("J0.4 LambdaCDM fits are unbiased (|pull of the mean| < 3)", all(abs(p["bias_in_standard_errors"]) < 3 for p in pulls.values()), pulls)

jd = J.Judge(1580)
mf = MockFactory(jd, truth, sn_offset=43.05088131604704)
n_ctrl = min(N, 1000)
c_same, c_scaled = [], []
for i in [r["i"] for r in recs[:n_ctrl]]:               # the mock indices actually present, in order
    mf.install(i)
    c_same.append(jd.chi2(truth["Om"], truth["h"], truth["wb"])["chi2"])
    mf.install(i, scale=1.05)
    c_scaled.append(jd.chi2(truth["Om"], truth["h"], truth["wb"])["chi2"])
check("J0.4 the mock generator is deterministic (same seeds give the campaign's chi2 at the truth)",
      float(np.max(np.abs(np.array(c_same) - c_t[:n_ctrl]))) < 1e-6, {"max_abs_difference": float(np.max(np.abs(np.array(c_same) - c_t[:n_ctrl])))})
ks_s = stats.kstest(np.array(c_scaled), "chi2", args=(DOF_TRUTH,))
control("J0.4 mocks with the noise scaled by 1.05 fail the chi2(1595) test", ks_s.pvalue < 0.01, {"ks_p": ks_s.pvalue, "mean": float(np.mean(c_scaled))})

# ---------------------------------------------------------------- J0.6
by_start = np.array([r["cpl_chi2_by_start"] for r in recs])
spread = by_start.max(axis=1) - by_start.min(axis=1)
check("J0.6 CPL improvement is never negative", D.min() > -1e-6, {"min": D.min()})
OUT["start_agreement"] = {"fraction_within_1e-4": float(np.mean(spread < 1e-4)), "max_spread": float(spread.max()),
                          "n_spread_above_1e-2": int(np.sum(spread > 1e-2))}
ks_d = stats.kstest(D, "chi2", args=(2,))
qs = [0.90, 0.95, 0.99]
Q = boot_quantiles(D, qs)
k_above = int(np.sum(D >= CEILING))
p_emp = (1 + k_above) / (N + 1)
ci = stats.binomtest(k_above, N).proportion_ci(0.95)
w0 = np.array([r["cpl"]["w0"] for r in recs])
wa = np.array([r["cpl"]["wa"] for r in recs])
at_edge = int(np.sum((np.abs(w0 - J.BOUNDS["w0"][0]) < 1e-4) | (np.abs(w0 - J.BOUNDS["w0"][1]) < 1e-4)
                     | (np.abs(wa - J.BOUNDS["wa"][0]) < 1e-4) | (np.abs(wa - J.BOUNDS["wa"][1]) < 1e-4) | (w0 + wa > -1e-3)))
OUT["J0.6"] = {
    "n_mocks": N, "ceiling_real_data": CEILING,
    "D_mean": float(D.mean()), "D_median": float(np.median(D)), "ks_p_against_chi2_2dof": float(ks_d.pvalue),
    "quantiles": Q,
    "null_fraction_at_or_above_ceiling": {"count": k_above, "p": p_emp, "ci95": [float(ci.low), float(ci.high)], "wilks_p_chi2_2dof": float(stats.chi2.sf(CEILING, 2))},
    "ceiling_exceeds_quantile": {str(q): bool(CEILING > Q[str(q)]["estimate"]) for q in qs},
    "cpl_fits_at_a_bound_or_at_the_w0_plus_wa_edge": at_edge,
    "rule_N_null_times_one_minus_q_at_least_10": {str(q): bool(N * (1 - q) >= 10 - 1e-9) for q in qs},
}
cov_w = np.cov(np.vstack([w0, wa]))
OUT["J0.6"]["resolution_in_the_w0_wa_plane"] = {
    "mean_w0": float(w0.mean()), "mean_wa": float(wa.mean()), "sd_w0": float(np.sqrt(cov_w[0, 0])), "sd_wa": float(np.sqrt(cov_w[1, 1])),
    "correlation": float(cov_w[0, 1] / np.sqrt(cov_w[0, 0] * cov_w[1, 1])),
    "note": "scatter of the CPL best fit over LambdaCDM mocks: two candidates closer than this cannot be told apart by the judge"}
print("J0.6", json.dumps(OUT["J0.6"], indent=1, default=float))
print("START AGREEMENT", OUT["start_agreement"])

extra = load(True)
if extra:
    main = {r["i"]: r for r in recs}
    d5 = np.array([main[r["i"]]["cpl"]["chi2"] - min(min(r["cpl_chi2_by_start"]), r["cpl_chi2_powell"]) for r in extra if r["i"] in main])
    dp = np.array([min(r["cpl_chi2_by_start"]) - r["cpl_chi2_powell"] for r in extra])
    OUT["cross_check"] = {"n": int(len(d5)), "two_start_minus_best_of_five_and_powell": {"max": float(d5.max()), "n_above_1e-3": int(np.sum(d5 > 1e-3))},
                          "nelder_mead_minus_powell": {"max": float(dp.max()), "min": float(dp.min())}}
    check("J0.6 two starts reach the minimum found by five starts and by Powell (within 1e-3) on the cross-check mocks",
          d5.max() < 1e-3, OUT["cross_check"])
else:
    OUT["cross_check"] = "not run"
    print("cross-check: not run")

# ---------------------------------------------------------------- single-candidate family (best case for sparseness)
OUT["single_point"] = {}
for tag in sorted({f.stem.split("_")[1] for f in DIR.glob("point_*_?.jsonl")}):
    rows = {}
    for f in DIR.glob(f"point_{tag}_?.jsonl"):
        for line in f.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                rows[r["i"]] = r
    S = np.array([rows[i]["S"] for i in sorted(rows)])
    k = int(np.sum(S >= CEILING))
    ci_s = stats.binomtest(k, len(S)).proportion_ci(0.95)
    m2 = CEILING                                             # Gaussian expectation if the point is the real best fit
    OUT["single_point"][tag] = {
        "w0": rows[next(iter(rows))]["w0"], "wa": rows[next(iter(rows))]["wa"], "n_mocks": int(len(S)),
        "S_mean": float(S.mean()), "S_std": float(S.std(ddof=1)), "S_max": float(S.max()),
        "gaussian_expectation_if_exact": {"mean": -m2, "std": 2 * float(np.sqrt(m2)), "z_of_real_value": float(np.sqrt(m2))},
        "quantiles": {str(q): float(np.quantile(S, q)) for q in (0.90, 0.95, 0.99)},
        "null_fraction_at_or_above_real_S": {"count": k, "p": (1 + k) / (len(S) + 1), "ci95": [float(ci_s.low), float(ci_s.high)]},
        "z_empirical": float((CEILING - S.mean()) / S.std(ddof=1)),
    }
    print("SINGLE POINT", tag, json.dumps(OUT["single_point"][tag], default=float))

OUT["env"] = {"python": sys.version.split()[0], "numpy": np.__version__}
ok_all = all(c["passed"] for c in OUT["checks"]) and all(c["failed_as_designed"] for c in OUT["controls"])
OUT["verdict"] = "PASS" if ok_all else "FAIL"
(VF / "journal" / "J0_4_6.json").write_text(json.dumps(OUT, indent=1, default=float))
print("VERDICT:", OUT["verdict"], f"({len(OUT['checks'])} checks, {len(OUT['controls'])} controls)")
sys.exit(0 if ok_all else 1)
