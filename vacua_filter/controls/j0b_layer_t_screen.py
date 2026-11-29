"""VF-J0b, part 2 -- the sparsity screen of the draft Layer T (option (b) of the VF-J0 stop point).

    python3 vacua_filter/controls/j0b_layer_t_screen.py

Question, fixed before the numbers: does a Layer T written in advance map the candidates to so few
(w0, wa) values that a positive result is possible on the present data? VF-J0 showed that this
needs essentially ONE prediction, lying on the best fit.

Inputs: journal/J0b_quintessence.json (slope -> (w0, wa), noise-free), the 1000 null mocks of
VF-J0 (curvature of the judge in the (w0, wa) plane), translate/hypothesis_sets.json, the 75
Nikulin triples. The real-data best fit enters only as the two RECORDED numbers of test X4.
NO real data vector is evaluated: every "estimate" below is a quadratic approximation, tier X.

Writes journal/J0b_layer_t_screen.json.
"""
import json
import pathlib
import sys

import numpy as np

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from judge import judge as J                         # noqa: E402
from calib import identifiability as I               # noqa: E402
from translate import layer_t as T                   # noqa: E402

OUT = {"checks": [], "controls": []}
Q99_DENSE, Q99_DENSE_HI, Q99_SINGLE = 9.33, 10.38, 6.04   # measured in VF-J0 (journal/J0_4_6.json)


def check(name, ok, detail):
    OUT["checks"].append({"name": name, "passed": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name, "|", json.dumps(detail, default=float)[:300])


def control(name, failed_as_designed, detail):
    OUT["controls"].append({"name": name, "failed_as_designed": bool(failed_as_designed), "detail": detail})
    print(("CTRL-OK " if failed_as_designed else "CTRL-BROKEN ") + name, "|", json.dumps(detail, default=float)[:300])


# ---------------------------------------------------------------- curvature of the judge, from the null mocks
recs = []
for f in sorted((VF / "journal" / "null_campaign").glob("part_?.jsonl")):
    recs += [json.loads(l) for l in f.read_text().splitlines() if l.strip()]
W = np.array([[r["cpl"]["w0"], r["cpl"]["wa"]] for r in recs])
F = np.linalg.inv(np.cov(W.T))
real_cpl, chi2_c = J.recorded_fit("cpl", 1580)
_, chi2_l = J.recorded_fit("lcdm", 1580)
W_REAL = np.array([real_cpl["w0"], real_cpl["wa"]])
D_REAL = chi2_l - chi2_c
W_LCDM = np.array([-1.0, 0.0])


def d2(a, b):
    v = np.asarray(a, float) - np.asarray(b, float)
    return float(v @ F @ v)


q_lcdm = d2(W_LCDM, W_REAL)
check("quadratic approximation: the recorded CPL improvement is reproduced by the mock curvature within 25 %",
      abs(q_lcdm / D_REAL - 1.0) < 0.25, {"quadratic": q_lcdm, "recorded": D_REAL})

# ---------------------------------------------------------------- slope -> (w0, wa)
table = [r for r in json.loads((VF / "journal" / "J0b_quintessence.json").read_text())["table"]]
ok_rows = sorted((r for r in table if r["verdict"] == "OK"), key=lambda r: r["lam"])
refused = [{"lam": r["lam"], "reason": r["reason"]} for r in table if r["verdict"] != "OK"]
LAM_MAX_OK = ok_rows[-1]["lam"]
lam2 = np.array([0.0] + [r["lam"] ** 2 for r in ok_rows])
w0s = np.array([-1.0] + [r["w0"] for r in ok_rows])
was = np.array([0.0] + [r["wa"] for r in ok_rows])
m2s = np.array([0.0] + [r["distance2_from_lcdm_asimov"] for r in ok_rows])


def point(lam):
    """(w0, wa, expected chi2 distance from LambdaCDM) by interpolation in lambda^2; None above the
    largest admitted slope (those models are REFUSED by the projection rule or have no solution)."""
    if lam > LAM_MAX_OK * (1 + 1e-9):
        return None
    x = lam * lam
    return float(np.interp(x, lam2, w0s)), float(np.interp(x, lam2, was)), float(np.interp(x, lam2, m2s))


mid = ok_rows[len(ok_rows) // 2]
others = [r for r in ok_rows if r is not mid]
p_mid = (float(np.interp(mid["lam"] ** 2, [0.0] + [r["lam"] ** 2 for r in others], [-1.0] + [r["w0"] for r in others])),
         float(np.interp(mid["lam"] ** 2, [0.0] + [r["lam"] ** 2 for r in others], [0.0] + [r["wa"] for r in others])))
check("interpolation in lambda^2: leaving one table row out reproduces it to better than 1 unit of chi2",
      d2(p_mid, (mid["w0"], mid["wa"])) < 1.0, {"left_out_lambda": mid["lam"], "chi2_error": d2(p_mid, (mid["w0"], mid["wa"]))})

# ---------------------------------------------------------------- candidates
sets = T.hypothesis_sets()
triples = json.loads((VF / "data" / "nikulin_triples.json").read_text())["triples"]
rows = T.candidates_E2(triples, sets)
for r in rows:
    p = point(r["lam"])
    if p is None:
        r.update({"verdict": "REFUSED", "reason": "slope above the largest one the (w0, wa) form can stand for"})
        continue
    w = (p[0], p[1])
    r.update({"verdict": "OK", "w0": p[0], "wa": p[1], "expected_chi2_against_it_if_lcdm_is_true": p[2],
              "estimate_chi2_above_best_fit": d2(w, W_REAL), "estimate_S": D_REAL - d2(w, W_REAL)})

summary = {}
for name in ("H1", "H2"):
    R = [r for r in rows if r["set"] == name]
    ok = [r for r in R if r["verdict"] == "OK"]
    pts = sorted({(round(r["w0"], 6), round(r["wa"], 6)) for r in ok})
    clusters = []                                  # greedy: a prediction joins a cluster if within 1 unit of chi2
    for p in pts:
        for c in clusters:
            if d2(p, c[0]) < 1.0:
                c.append(p)
                break
        else:
            clusters.append([p])
    lams = sorted({round(r["lam"], 6) for r in R})
    summary[name] = {
        "n_rows": len(R), "n_refused": len(R) - len(ok), "distinct_slopes": lams,
        "distinct_predictions": len(pts), "distinguishable_predictions_at_1_unit_of_chi2": len(clusters),
        "estimate_S_max": max((r["estimate_S"] for r in ok), default=None),
        "estimate_S_min": min((r["estimate_S"] for r in ok), default=None),
        "n_estimated_above_single_candidate_99": sum(1 for r in ok if r["estimate_S"] > Q99_SINGLE),
        "n_estimated_excluded_at_99": sum(1 for r in ok if r["estimate_chi2_above_best_fit"] > Q99_DENSE_HI),
        "n_expected_excluded_if_lcdm_true": sum(1 for r in ok if r["expected_chi2_against_it_if_lcdm_is_true"] > Q99_DENSE_HI),
    }
    # gate VF-I inside the family: rows = triples, columns = draws; score = -(expected chi2 against it under LambdaCDM)
    draws = [d["label"] for d in sets[name]["draws"]]
    geos = sorted({tuple(r["geometry"]) for r in R})
    lookup = {(tuple(r["geometry"]), r["draw"]): r for r in R}
    if all(lookup[(g, d)]["verdict"] == "OK" for g in geos for d in draws):
        S = np.array([[-lookup[(g, d)]["expected_chi2_against_it_if_lcdm_is_true"] for d in draws] for g in geos])
        summary[name]["gate_VF_I"] = I.gate(S, min_share=0.5, seed=11) if len(draws) >= 2 else {"verdict": "REFUSED", "reason": "one hypothesis draw only"}
    else:
        summary[name]["gate_VF_I"] = {"verdict": "REFUSED", "reason": "some candidates of the set are refused by the projection rule"}
    print(name, json.dumps(summary[name], default=float, indent=1))

OUT["summary"] = summary
OUT["refused_slopes_in_table"] = refused
OUT["recorded_real_best_fit"] = {"w0": W_REAL[0], "wa": W_REAL[1], "improvement": D_REAL}
OUT["thresholds_from_VF_J0"] = {"dense_99": Q99_DENSE, "dense_99_upper": Q99_DENSE_HI, "single_candidate_99": Q99_SINGLE}
OUT["candidates"] = [{k: (list(v) if isinstance(v, tuple) else v) for k, v in r.items()} for r in rows]

# ---------------------------------------------------------------- the verdict of option (b)
positive_possible = any(s["n_estimated_above_single_candidate_99"] > 0 and s["distinguishable_predictions_at_1_unit_of_chi2"] <= 2
                        and s["gate_VF_I"].get("verdict") == "PASS" for s in summary.values())
OUT["option_b"] = {
    "criterion": "a hypothesis set with at most 2 distinguishable predictions, passing gate VF-I, with a prediction estimated above the single-candidate 99 % threshold",
    "met": bool(positive_possible)}
print("OPTION (b):", json.dumps(OUT["option_b"]))

# control: the screen must be able to say yes -- a made-up set with one prediction on the recorded best fit
fake_S = D_REAL - d2(W_REAL, W_REAL)
control("the criterion is not vacuous: a made-up single prediction placed on the recorded best fit would meet the score condition",
        fake_S > Q99_SINGLE, {"estimate_S": fake_S, "threshold": Q99_SINGLE})

ok_all = all(c["passed"] for c in OUT["checks"]) and all(c["failed_as_designed"] for c in OUT["controls"])
OUT["verdict"] = "PASS" if ok_all else "FAIL"
(VF / "journal" / "J0b_layer_t_screen.json").write_text(json.dumps(OUT, indent=1, default=float))
print("VERDICT:", OUT["verdict"], f"({len(OUT['checks'])} checks, {len(OUT['controls'])} controls)")
sys.exit(0 if ok_all else 1)
