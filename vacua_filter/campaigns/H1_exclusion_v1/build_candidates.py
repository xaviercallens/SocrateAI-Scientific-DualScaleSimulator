"""Campaign H1-exclusion-v1, step 1 (BEFORE the freeze): the candidate list.

For each slope of hypothesis set H1 (translate/hypothesis_sets.json), the exact model is solved and
projected on (w0, wa) by the registered rule (translate/quintessence.py). Noise-free model vectors
only: the judge is built WITHOUT allow_real, so no real data vector can be installed here.

    python3 vacua_filter/campaigns/H1_exclusion_v1/build_candidates.py

Writes candidates.json next to this file. The file is then frozen (FROZEN.json) with the registration.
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

HERE = pathlib.Path(__file__).resolve().parent
VF = HERE.parents[1]
sys.path.insert(0, str(VF))
from judge import judge as J                    # noqa: E402
from translate import layer_t as T              # noqa: E402
from translate import quintessence as Q         # noqa: E402

ref, _ = J.recorded_fit("lcdm", 1580)
ref = {k: ref[k] for k in ("Om", "h", "wb")}
jd, jx = J.Judge(1580), J.Judge(1580)
assert jd.data_kind == "none" and jd._real is None and jx._real is None
out = []
for d in T.hypothesis_sets()["H1"]["draws"]:
    lam = T.lambda_single(d["n"], d["k"]) if "n" in d else d["lam"]
    r = Q.project(jd, jx, lam, ref)
    row = {"label": d["label"], "source": d["source"], "caveated": bool(d.get("caveated", False)), "lam": lam,
           "verdict": r["verdict"], "reason": r.get("reason")}
    if r["verdict"] == "OK":
        row.update({"w0": r["w0"], "wa": r["wa"], "projection_residual": r["residual"],
                    "chi2_against_it_if_lcdm_is_true": r["distance2_from_lcdm_asimov"]})
    out.append(row)
    print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in row.items() if k != "source"}), flush=True)

# reproducibility against the table of VF-J0b for the slopes present in both
table = {round(r["lam"], 9): r for r in json.loads((VF / "journal" / "J0b_quintessence.json").read_text())["table"] if r["verdict"] == "OK"}
for row in out:
    t = table.get(round(row["lam"], 9))
    if t and row["verdict"] == "OK":
        assert abs(t["w0"] - row["w0"]) < 1e-6 and abs(t["wa"] - row["wa"]) < 1e-6, (row["lam"], t["w0"], row["w0"])
(HERE / "candidates.json").write_text(json.dumps({
    "campaign": "H1-exclusion-v1", "hypothesis_set": "H1 (single runaway)", "reference_nuisance_point": ref,
    "projection_tolerance": Q.TOLERANCE, "candidates": out}, indent=1) + "\n")
print("wrote candidates.json:", sum(1 for r in out if r["verdict"] == "OK"), "admitted,", sum(1 for r in out if r["verdict"] != "OK"), "refused")
