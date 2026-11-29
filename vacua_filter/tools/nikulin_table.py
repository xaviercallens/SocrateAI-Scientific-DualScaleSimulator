"""The Nikulin triples (r, a, delta) of non-symplectic involutions on K3, generated from the
existence conditions as printed, and the Borcea-Voisin Hodge numbers. Input table for VF-J2.

Source of the conditions (tier L; read on 2026-11-29, pp. 121-122):
  V. Alexeev, V. V. Nikulin, "Classification of log del Pezzo surfaces of index <= 2",
  arXiv:math/0406536v6, Theorem 9.9, conditions 1)-7), and the sentence after it: the triples are
  the (r, a, delta) such that both (1, r-1, a, delta) and (2, 20-r, a, delta) satisfy 1)-7).
Count expected: 75 (Goto, Livne, Yui, arXiv:1212.3399v5, Theorem 2.1, attributing it to Nikulin).
Hodge numbers (tier L): h11 = 5 + 3r - 2a, h21 = 65 - 3r - 2a (Artebani, Boissiere, Sarti,
  arXiv:1501.07895v1, p. 5; Cattaneo, Garbagnati, arXiv:1312.3481v1, Prop. 4.1, also in the form
  h11 = 11 + 5N - N', h21 = 11 + 5N' - N with N fixed curves of total genus N').
  At (10,10,0) the fixed locus is empty (N = N' = 0): the N-form gives (11, 11), the (r, a)-form
  would give (15, 15). The value (11, 11) is printed for this free quotient in Ferrara, Harvey,
  Strominger, Vafa, arXiv:hep-th/9505162v2, section 2 (pinned 2026-11-29, LITERATURE_PINS.md).

    python3 vacua_filter/tools/nikulin_table.py            checks + controls; exit 0 only if all hold
    python3 vacua_filter/tools/nikulin_table.py --emit     also writes vacua_filter/data/nikulin_triples.json
"""
import json
import pathlib
import sys

VF = pathlib.Path(__file__).resolve().parents[1]


def exists(tp, tm, a, d, skip=None):
    """Theorem 9.9: an even 2-elementary lattice with invariants (t+, t-, a, delta) exists iff 1)-7).
    `skip` drops one numbered condition (used by the controls only)."""
    if a < 0 or tp < 0 or tm < 0:
        return False
    s = tp - tm
    conds = {
        1: a <= tp + tm,
        2: (tp + tm + a) % 2 == 0,
        3: (s % 4 == 0) if d == 0 else True,
        4: (d == 0 and s % 8 == 0) if a == 0 else True,
        5: (s % 8 in (1, 7)) if a == 1 else True,
        6: (d == 0) if (a == 2 and s % 8 == 4) else True,
        7: (s % 8 == 0) if (d == 0 and a == tp + tm) else True,
    }
    return all(v for k, v in conds.items() if k != skip)


def triples(skip=None):
    return [(r, a, d) for r in range(1, 21) for a in range(0, 23) for d in (0, 1)
            if exists(1, r - 1, a, d, skip) and exists(2, 20 - r, a, d, skip)]


def fixed_locus(r, a, d):
    """(N, N'): number of fixed curves and the sum of their genera (Artebani-Sarti-Taki,
    arXiv:0903.3481v2, Theorem 3.1)."""
    if (r, a, d) == (10, 10, 0):
        return 0, 0
    if (r, a, d) == (10, 8, 0):
        return 2, 2
    g, k = (22 - r - a) // 2, (r - a) // 2
    return k + 1, g


def hodge(r, a, d):
    n, n1 = fixed_locus(r, a, d)
    return 11 + 5 * n - n1, 11 + 5 * n1 - n


def run(emit=False):
    T = triples()
    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        ok = ok and bool(cond)
        print(("PASS " if cond else "FAIL ") + name, detail)

    check("75 triples", len(T) == 75, f"(got {len(T)}; delta=0: {sum(1 for t in T if t[2] == 0)}, delta=1: {sum(1 for t in T if t[2] == 1)})")
    check("(10,10,0) and (10,8,0) are in the table", (10, 10, 0) in T and (10, 8, 0) in T)
    check("r + a even and a <= min(r, 22 - r) for every triple", all((r + a) % 2 == 0 and a <= min(r, 22 - r) for r, a, _ in T))
    generic = [t for t in T if t != (10, 10, 0)]
    check("N-form equals the (r, a)-form on the 74 triples other than (10,10,0)",
          all(hodge(*t) == (5 + 3 * t[0] - 2 * t[1], 65 - 3 * t[0] - 2 * t[1]) for t in generic))
    check("the two forms differ at (10,10,0): (11,11) against (15,15)", hodge(10, 10, 0) == (11, 11) and (5 + 30 - 20, 65 - 30 - 20) == (15, 15))
    check("Euler number 2(h11 - h21) = 12(r - 10) on all 75", all(2 * (hodge(*t)[0] - hodge(*t)[1]) == 12 * (t[0] - 10) for t in T))
    check("both Hodge numbers positive on all 75", all(min(hodge(*t)) > 0 for t in T))
    S = set(T)
    no_mirror = sorted(t for t in T if (20 - t[0], t[1], t[2]) not in S)
    print("INFO triples whose image under r -> 20 - r is not in the table:", no_mirror)
    check("mirror images, where present, exchange h11 and h21",
          all(hodge(20 - r, a, d) == hodge(r, a, d)[::-1] for r, a, d in T if (20 - r, a, d) in S and (r, a, d) != (10, 10, 0)))

    # controls: the count must be sensitive to the conditions that carry it
    counts = {k: len(triples(skip=k)) for k in range(1, 8)}
    print("INFO count with one condition dropped:", counts)
    sensitive = [k for k, v in counts.items() if v != 75]
    check("CONTROL dropping a condition changes the count (for at least five of the seven)", len(sensitive) >= 5, f"(sensitive: {sensitive})")
    check("CONTROL the (r, a)-form applied blindly would fail the Enriques value", (5 + 30 - 20, 65 - 30 - 20) != hodge(10, 10, 0))

    if emit and ok:
        rows = [{"r": r, "a": a, "delta": d, "N": fixed_locus(r, a, d)[0], "N_prime": fixed_locus(r, a, d)[1],
                 "h11": hodge(r, a, d)[0], "h21": hodge(r, a, d)[1], "euler": 12 * (r - 10)} for r, a, d in T]
        out = {"source_conditions": "Alexeev-Nikulin arXiv:math/0406536v6 Theorem 9.9 (pp. 121-122)",
               "source_count": "Goto-Livne-Yui arXiv:1212.3399v5 Theorem 2.1",
               "source_fixed_locus": "Artebani-Sarti-Taki arXiv:0903.3481v2 Theorem 3.1",
               "source_hodge": "Cattaneo-Garbagnati arXiv:1312.3481v1 Prop. 4.1; Artebani-Boissiere-Sarti arXiv:1501.07895v1 p. 5",
               "source_enriques": "Ferrara-Harvey-Strominger-Vafa arXiv:hep-th/9505162v2 section 2: h11 = h21 = 11 for the free quotient (10,10,0)",
               "count": len(rows), "count_if_condition_dropped": counts, "no_mirror_in_table": no_mirror, "triples": rows}
        (VF / "data" / "nikulin_triples.json").write_text(json.dumps(out, indent=1))
        print("wrote data/nikulin_triples.json")
    print("VERDICT:", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if run(emit="--emit" in sys.argv) else 1)
