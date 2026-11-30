"""Layer T (DRAFT, not frozen): from discrete data of a candidate to the slope of an exponential
runaway, under labelled hypotheses. Every output is tier C. The slope is turned into (w0, wa) by
translate/quintessence.py.

Two hypothesis sets (the register asks for at least two):

  H1 "single runaway".  One modulus Phi with Kahler potential K = -n ln(Phi + conj Phi) runs away in a
      potential V ~ (Re Phi)^(-k).  Canonical field: phi = sqrt(n/2) ln(Re Phi), so
          lambda = k * sqrt(2 / n).
      The pair (n, k) is a property of the FAMILY and of which effect generates the potential; it
      does not depend on the candidate inside the family.

  H2 "assisted runaway".  N moduli with identical exponential potentials of slope lambda_1 act as one
      field of slope
          lambda_eff = lambda_1 / sqrt(N),
      and N is read off the candidate (here: N = h11, the number of Kahler-type moduli).

The admissible (n, k), lambda_1 and the reading of N are listed, with their sources, in
translate/hypothesis_sets.json. Nothing here is chosen by looking at data.
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent


def lambda_single(n, k):
    return k * math.sqrt(2.0 / n)


def lambda_assisted(lambda_1, N):
    if N < 1:
        raise ValueError("N must be at least 1")
    return lambda_1 / math.sqrt(N)


def hypothesis_sets(path=None):
    return json.loads(pathlib.Path(path or HERE / "hypothesis_sets.json").read_text())


def candidates_E2(triples, sets):
    """Rows: one per (Nikulin triple, hypothesis draw). `triples` is data/nikulin_triples.json['triples']."""
    rows = []
    for t in triples:
        geo = (t["r"], t["a"], t["delta"])
        for d in sets["H1"]["draws"]:
            lam = lambda_single(d["n"], d["k"]) if "n" in d else d["lam"]      # (n, k) when the source gives them
            if "n" in d and "lam" in d and abs(lam - d["lam"]) > 1e-9:
                raise ValueError(f"{d['label']}: lambda {d['lam']} does not equal k sqrt(2/n) = {lam}")
            rows.append({"geometry": geo, "set": "H1", "draw": d["label"], "lam": lam})
        for d in sets["H2"]["draws"]:
            N = t[d["N_from"]]
            rows.append({"geometry": geo, "set": "H2", "draw": d["label"], "lam": lambda_assisted(d["lambda_1"], N), "N": N})
    return rows
