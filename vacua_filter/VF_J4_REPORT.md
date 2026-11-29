# VF-J4 — a generator and formal certificates for family VF-E4 (2026-11-29)

Owner's choice: "go for 1" — build the generator for the fourth family **as a formal-layer exercise
only, with no real-data campaign**. Nothing here is scored against data, and no flux is treated.
Evidence: `journal/J1_J2_lean_gate.json`, `data/toric_bases.json`. Rules and their sources:
`LITERATURE_PINS.md` §5.

## 1. What was built

**A generator with an oracle** (`generators/toric_bases.py`). Candidates are smooth complete toric
threefolds B; over each, the generic elliptic fibration y² = x³ + f x + g. For every ray, wall and
cone of the fan the oracle computes the multiplicities of generic f and g, and produces two
certificates that need no enumeration to check:

- an **upper bound**: one witness monomial with that multiplicity;
- a **lower bound**: integers μ > 0, l_j ≥ 0 with μ·Σ_{i∈S} v_i = Σ_j l_j v_j, an exact optimal
  solution of a small linear programme, from which every monomial has multiplicity at least the
  stated value.

If the two do not meet, the base is refused, never approximated. In the present family they meet
everywhere.

**A first family of 37 bases**: P³, (P¹)³, the P¹-bundles P(O ⊕ O(n)) over P² for n = 0, …, 20, and
F_m × P¹ for m = 0, …, 13.

| | admitted | rejected | refused |
|---|---|---|---|
| 37 bases | 25 | 12 | 0 |

Rejected: n = 19, 20 and F₁₃ × P¹ — orders (4, 6) on a divisor; n = 13, …, 17 and F_m × P¹ for
m = 9, …, 12 — orders (4, 5) on a divisor whose leading coefficient of g vanishes on a curve, where
the orders reach (4, 6). Among the admitted, the non-trivial types over a divisor are: III (n = 4),
I₀* (n = 5, 6; F₄ × P¹), IV (F₃ × P¹), IV* (n = 7, 8, 9; F₅, F₆ × P¹), III* (n = 10, 11, 12;
F₇, F₈ × P¹), II* (n = 18).

**Nine Lean theorems** (`lean/VacuaFilter/Toric{Defs,Data,Statements,Proofs}.lean`, core Lean only):
the orders-to-type table at its characteristic points; 37 bases listed; every fan passes its three
combinatorial checks; every stratum of every base has a valid certificate for both multiplicities;
the leading coefficients are examined wherever they must be; the verdict recorded for each base is
the one its certified numbers give; `kodaira_minimal` — an admitted base has no non-minimal stratum
and no vanishing leading coefficient; 25 are admitted; the types over the divisors are as listed.

## 2. A check that mattered

The first version of the oracle looked at toric strata only. It **wrongly admitted nine bases**:
n = 13, …, 17 and F_m × P¹ for m = 9, …, 12. In these the orders on a divisor are (4, 5), and the
leading coefficient of g is a section of a non-trivial line bundle on that divisor, so it vanishes
on a curve that is not a toric stratum. The error was caught before anything was sent to Lean, by
comparing the verdicts with what is known for these families, and the check was added with its own
certificates. The corrected oracle then agrees with the published statement in every case: valid
bases for n = 0, …, 12 and n = 18 — fourteen of them — and "a codimension two (4, 6) locus associated
with a curve on S" for 13 ≤ n ≤ 17 (Morrison–Taylor, read on the page). The published list was not
used to build the oracle.

A control now guards it: with the rule weakened so that such curves are ignored, the Lean build fails.

## 3. Gates, exit codes read from the tools

All three data files regenerate identically: 0, 0, 0. `lake build`: 0 (15 jobs). No `sorry`: 0.
Axiom audit: 0 — **29 theorems audited, 0 failing** (13 + 7 + these 9). Lock: 0.

Negative controls, each seen red on a temporary copy: a `sorry` (build 0, grep 1, audit 1);
"37" → "38"; "25" → "26"; one ray of P³ altered; the rule on curves inside divisors removed — each
fails to build; and the six controls of the earlier milestones again.

## 4. What this does not certify

- **The rules.** Which orders are non-minimal and the orders-to-type table are literature. The
  criterion for curves inside a divisor is this programme's own derivation; it is printed in no
  source read, and is validated only by the comparison of §2.
- **Completeness of a fan.** Lean checks three combinatorial facts; that they make the fan complete
  and free of overlap is an argument outside Lean.
- **Points.** Orders (4, 6) at a point that is not a toric fixed point are not searched for. The
  literature leaves their status open; only (8, 12) at toric points is tested.
- **The gauge algebra.** Only the type by orders is given; the algebra also depends on monodromy.
- **Fluxes, the Euler number, the tadpole, Hodge numbers.** None is treated. The Euler formula is
  pinned but applies to smooth Weierstrass models only, which excludes every base with a
  non-trivial type above.
- **The family.** 37 bases chosen by hand. This is not a classification of anything.
- **Any link to the level-7 or level-12 families.** No fibre type here is attached to any locus of
  those families; Stream 2's ledger forbids such labels, and nothing in this exercise concerns them.
- **Review.** Statements not yet reviewed by the owner; producer = verifier; no second party.

## 5. What would come next, if wanted

More bases (blow-ups of the present ones; the generator takes any fan); the intersection numbers
and the Euler number for the smooth cases; reflexivity. Each is formal-layer work. None changes the
result of `VF_J0_REPORT.md`: a real-data campaign on this family cannot return a positive result on
the present data.

## 6. Reproduce

    python3 vacua_filter/generators/toric_bases.py
    python3 vacua_filter/tools/lean_gate.py
    python3 vacua_filter/tools/lean_gate.py --negative-control

---
Generated-by: Claude (Fable 5.2), with one reading agent | Verified-by: the gates above; the
comparison with the published list for P¹-bundles over P² | Reviewed-by: N (producer = verifier;
statements not yet reviewed by the owner)
