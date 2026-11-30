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

More bases (blow-ups of the present ones; the generator takes any fan); reflexivity; fluxes. The
intersection numbers and the Euler number for the smooth cases were done next (§6). Each is
formal-layer work. None changes the
result of `VF_J0_REPORT.md`: a real-data campaign on this family cannot return a positive result on
the present data.

## 6. Second step (VF-J4b): intersection numbers, Euler number, tadpole budget

Done after a further "continue" from the owner. Still formal layer only; still no flux.

**Oracle** (`generators/toric_intersections.py`). The triple intersection numbers D_i·D_j·D_k of each
base, computed from the fan: 1 on a cone, 0 on other distinct triples, the rest from the linear
relations. From them c₁³, and c₁·c₂, which must be 24 on every smooth complete toric threefold — a
check that does not depend on the base. **It is 24 on all 37.**

**Euler number.** The formula χ = 12 ∫ c₁(c₂ + 30c₁²) holds "precisely for elliptic four-folds with
(i) a section, and (ii) a smooth Weierstrass model" (Sethi–Vafa–Witten, read on the page). It is
applied only to the 9 bases flagged `smooth`: no stratum on which generic (f, g) are forced to
vanish to orders (≥1, ≥2).

| base | c₁³ | χ | χ/24 | published (Klemm–Lian–Roan–Yau, Tab. 6.1) |
|---|---|---|---|---|
| P³ | 64 | 23328 | 972 | 64, 23328 |
| (P¹)³, also as F₀ × P¹ | 48 | 17568 | 732 | 48, 17568 |
| P(O ⊕ O(0)) over P² | 54 | 19728 | 822 | 54, 19728 |
| P(O ⊕ O(1)) over P² | 56 | 20448 | 852 | 56, 20448 |
| P(O ⊕ O(2)) over P² | 62 | 22608 | 942 | 62, 22608 |
| F₁ × P¹ | 48 | 17568 | 732 | 48, 17568 |
| P(O ⊕ O(3)) over P² | 72 | 26208 | 1092 | not in the table (not Fano) |
| F₂ × P¹ | 48 | 17568 | 732 | not in the table (not Fano) |

On the six bases the table covers, the oracle's c₁³ and χ equal the printed ones. The table was read
on the page and was not used to build the oracle.

**Seven more Lean theorems** (`lean/VacuaFilter/ToricInter{Defs,Data,Statements,Proofs}.lean`): each
of the 37 tables satisfies the defining relations, with its c₁³ and c₁·c₂ = 24; the flag is the
stated condition on the certified multiplicities; 9 are flagged; a flagged base is an admitted one;
on the flagged bases χ = 24·(χ/24) with χ/24 a positive integer; for the six published bases the
certified c₁³ is the printed one, the formula gives the printed χ, and the printed Hodge numbers
satisfy χ = 6(8 + h¹¹ + h³¹ − h²¹); and the four numbers for P³.

**Gates.** All four data files regenerate identically. `lake build`: 0 (19 jobs). No `sorry`: 0.
Axiom audit: 0 — **36 theorems audited, 0 failing**. Lock: 0. Six new negative controls seen red:
"9" → "10"; χ(P³) altered; one intersection number altered; c₁·c₂ required to be 25; a published
Euler number altered; a published Hodge number altered. Sixteen mutations in all across the layer,
each failing to build, plus the `sorry` control.

**What this second step does not certify.**
- **Smoothness.** The flag is a certified necessary condition. That it makes the generic Weierstrass
  model smooth is an argument outside Lean. For the two flagged bases not in the published table,
  the Euler number is the formula's value under that hypothesis, with no independent check.
- **The formula and the Hodge numbers** are literature; Lean checks arithmetic on them.
- **Flux.** χ/24 is the budget with no flux. No quantisation condition and no flux is treated.
- **The other 28 bases.** No Euler number is given where the model is not smooth: the formula
  "does not hold" there, in its authors' words.

## 7. Third step (VF-J4c): a generator that produces bases, and the 18 Fano threefolds

Done after a further "Continue" from the owner. Still formal layer only.

**The generator** (`generators/toric_blowups.py`) no longer takes a hand-written list. It starts from
projective bundles with small twists and closes them under toric blow-ups of points and of curves,
identifying fans up to lattice isomorphism by a canonical form. Up to 8 rays it produces **4 639
fans**: 1, 8, 44, 359 and 4 227 with 4, 5, 6, 7 and 8 rays.

**Benchmark.** Among them the Fano test selects **18**. The classification of smooth toric Fano
threefolds has 18 members, and Klemm–Lian–Roan–Yau print, for each, the Picard number, c₁³ and the
Euler number of the Weierstrass fourfold (Tab. 6.1, read on the page). **The generated 18 carry
exactly the 18 printed triples.** The table was used only to compare. Earlier steps had covered
six of these rows; this covers all of them, and it also tests the blow-up moves and the
isomorphism test, since a wrong count or a wrong c₁³ on any of the twelve new rows would show.

**Nine more Lean theorems** (`lean/VacuaFilter/ToricFano{Defs,Data,Statements,Proofs}.lean`): 18 fans
are listed; each passes the fan checks and has a certificate for every stratum; none has forced
orders (≥1, ≥2); `reflexive_certified` — each passes the Fano test, so its ray polytope is reflexive
with the cones as facets; each table of intersection numbers satisfies its relations; in order, the
(Picard number, c₁³, Euler number by the formula) are the 18 printed triples; the 18 are pairwise
non-isomorphic, separated by six numbering-independent invariants; and of the 37 bases of the first
family only 7 pass the Fano test, so the test can fail.

**Gates.** Five data files regenerate identically. `lake build`: 0 (23 jobs). No `sorry`: 0. Axiom
audit: 0 — **45 theorems audited, 0 failing**. Lock: 0. Four new negative controls seen red: "18" →
"19"; one printed triple altered; "7" → "8"; the Fano test weakened from "≤ 0" to "≤ 1". Twenty
mutations in all across the layer, each failing to build, plus the `sorry` control.

**What this third step does not certify.**
- **That there are only 18.** That is the classification theorem. Lean certifies the list it is given;
  that the generator finds 18 and no more is a Python result.
- **The generator itself**: the closure under blow-ups, the seed list and the isomorphism test are
  Python. They are validated by the benchmark, not proved.
- **The other 4 621 fans.** Only the 18 Fano ones were analysed and certified. The rest are generated
  and counted, nothing more.
- **The Fano test as a geometric statement**, the Euler formula and its smoothness hypothesis: as before.

## 8. Fourth step (VF-J4d): the survey of the generated fans

Done after a further "Continue" from the owner (2026-11-30). Still formal layer only.

**Survey** (`generators/toric_survey.py`, tier B; `data/toric_survey_rays_le_8.json`). The
vanishing-order oracle run over all 4 639 fans of the blow-up generator:

| rays | fans | admitted | rejected | refused | admitted with a forced singular fibre | no forced orders (≥1, ≥2) | Fano |
|---|---|---|---|---|---|---|---|
| 4 | 1 | 1 | 0 | 0 | 0 | 1 | 1 |
| 5 | 8 | 8 | 0 | 0 | 0 | 7 | 4 |
| 6 | 44 | 41 | 3 | 0 | 6 | 26 | 7 |
| 7 | 359 | 273 | 68 | 18 | 80 | 85 | 4 |
| 8 | 4 227 | 2 198 | 1 365 | 664 | 917 | 343 | 2 |
| all | 4 639 | 2 521 | 1 436 | 682 | 1 003 | 462 | 18 |

- **Rejected** means orders (4, 6) on a divisor or a curve, or (8, 12) at a point: every rejection
  in this set is on a toric stratum; none comes only from a curve inside a divisor.
- **Refused** means the oracle could not produce a certificate: its lower bound did not meet its
  witness. It refuses rather than approximate. 682 fans, 15 % of the set, all with 7 or 8 rays.
  A sharper lower-bound certificate would be needed for them.
- **Types** over toric divisors of the admitted fans with 8 rays: IV 393, I₀* 295, III 160, IV* 86,
  II 5. No III* or II* appears up to 8 rays in this set.
- **An observed regularity.** On all 3 957 analysed fans, "no forced orders (≥1, ≥2) on any stratum"
  holds exactly when the weak Fano test passes (the anticanonical class is nef). Counts: 1, 7, 26,
  85, 343. Observed, not proved.

**Eleven more Lean theorems** (`lean/VacuaFilter/ToricSmall{Defs,Data,Statements,Proofs}.lean`), on
**every fan with at most 6 rays** — 53 of them, none refused: fan checks; a certificate for every
stratum; leading coefficients; verdicts (50 admitted, 3 rejected); intersection numbers with
c₁·c₂ = 24; 12 Fano and 34 weak Fano; among the admitted, 6 with a forced singular fibre (2 of type
III, 3 of type IV, 1 of type I₀*); and `smooth_iff_weak_fano` — the regularity above, proved on the
three certified lists (53 + 37 + 18 fans).

**Gates.** Six data files regenerate identically. `lake build`: 0 (27 jobs). No `sorry`: 0. Axiom
audit: 0 — **56 theorems audited, 0 failing**. Lock: 0. Four new negative controls seen red: "53" →
"54"; "50" → "51"; the count of type IV altered; the weak Fano test tightened. Twenty-four
mutations in all across the layer, each failing to build, plus the `sorry` control.

**What this fourth step does not certify.**
- **The fans with 7 and 8 rays.** Their verdicts are Python (tier B, each with the oracle's own
  certificates, none re-checked in Lean). Lean covers the 53 with at most 6 rays.
- **Completeness of the set.** These are the fans the seeds and blow-ups reach. Nothing shows they
  are all the smooth complete toric threefolds with that many rays.
- **The 682 refused fans.** Nothing is known about them from this work.
- **The regularity as a theorem.** It is checked on the fans listed, in Lean on 108 of them.

## 9. Fifth step (VF-J4e): a sharper certificate for the 682 refused fans

Done on 2026-11-30, with the commit step of the owner's "commit, push, merge and release and update
memory". Formal layer only; tier B for all 682 fans, and tier A (Lean) for the 18 with seven rays.

**Why the first oracle refused them.** The verdict of a fan never depended on a certificate: the exact
multiplicities are minima over an enumerated list of lattice points. A certificate is the
enumeration-free proof of the lower bound, the form a Lean check can repeat. The first oracle's proof
is one linear combination of the inequalities ⟨m, v_j⟩ ≥ −n, rounded up; on a curve or a point it
falls short of the true minimum by one or two. "Refused" in §8 therefore meant "no certificate in the
form Lean can check", not "verdict unknown".

**The sharper certificate** (`generators/toric_tight.py`): Chvátal–Gomory cuts. A cut is an integer
vector t, a bound b and integers μ > 0, l ≥ 0 over the constraints before it, with Σ l_j u_j = μ t and
μ (b − 1) < Σ l_j b_j; for an integer m this gives ⟨m, t⟩ ≥ b. The first oracle's certificate is the
case with no cut. Cuts are found by exact vertex enumeration of the monomial polytope, in directions
from the rays, the strata, and the primitive vectors of [−K, K]³ (K raised 2, 3, 4 only while a gap
remains). Every certificate is then re-checked by a separate exact verifier (`verify_n`, integer
arithmetic, independent of the polytope code).

| of the 682 | 7 rays | 8 rays | all |
|---|---|---|---|
| fans | 18 | 664 | 682 |
| certified | 18 | 664 | **682** |
| still refused | 0 | 0 | 0 |
| admitted | 14 | 344 | 358 |
| rejected | 4 | 320 | 324 |
| admitted with a forced singular fibre | 12 | 312 | 324 |
| direction pool K = 2 / 3 / 4 | 18 / 0 / 0 | 661 / 1 / 2 | 679 / 1 / 2 |
| most cuts for one fan | 4 | 10 | 10 |

**Controls.** Consistency: on the first 300 fans the first oracle had certified, the new one returns
the same status, orders and types (300 of 300). Verifier: seven corruptions of a certificate — a cut one
too strong, a wrong μ, a changed combination, a negative multiplier, a stratum bound one too strong, a
changed stratum combination, a certificate of the wrong length — are all rejected, and the clean one is
accepted (`--selftest`).

**Over all 4 639 fans** (first oracle's 3 957 plus these 682; `data/toric_survey_rays_le_8.json` and
`data/toric_survey_refused_resolved.json`): **2 879 admitted, 1 760 rejected, 0 refused.** 1 327 of
the admitted carry a forced singular fibre, 1 552 do not. Types over toric divisors of the admitted:
IV 638, I₀* 389, III 260, IV* 104, II 61; none of type III* or II*. By rays, admitted/rejected:
4: 1/0 · 5: 8/0 · 6: 41/3 · 7: 287/72 · 8: 2 542/1 685. The regularity of §8 ("no forced orders
(≥1, ≥2)" ⟺ weak Fano) now holds on all 4 639 fans, 682 of them new; none of the 682 is weak Fano.

**In Lean (added later the same day, on "Continue").** `ToricTightDefs/Data/Statements/Proofs.lean`:
the cut format (`Cut`, `Low`, `BaseT`; `stepOK` checks μ > 0, l ≥ 0, Σ l_j u_j = μ t and
μ (b − 1) < Σ l_j b_j against the constraints before it) and five theorems on the **18 seven-ray
fans**: they are 18 (`tight_count`); every cut, every stratum step, every fan, residual and verdict
checks (`tight_ok`); every one carries a cut (`tight_has_cuts`); 14 admitted (`tight_admitted_count`);
12 of the admitted carry a forced singular fibre, with 3 of type III, 8 of IV, 2 of I₀*, 1 of II
(`tight_types`). Gates: seven data files regenerate identically; `lake build` 0 (31 jobs); no `sorry` 0;
axiom audit 0, **61 theorems audited, 0 failing**; lock 0. Controls seen red: "18" → "19"; "14" → "15";
a cut required one too strong; a stratum bound shifted by one; cuts ignored in the stratum proof; a
cut bound tampered in the data. One planned control did not fail — relaxing "l ≥ 0" still builds,
because the genuine data has no negative multiplier; it tests nothing and was replaced.

**The 664 eight-ray fans in Lean (added 2026-11-30, on the owner's "complete the certification").**
`ToricTight8{Data,Statements,Proofs}.lean` and `ToricTight8ProofsG0..G7.lean`: four theorems on the **664 fans with
8 rays** that the first oracle refused — they are 664 (`tight8_count`); every cut, stratum step, fan, residual and verdict checks
(`tight8_ok`); 344 admitted, 320 rejected (`tight8_admitted_count`); 312 of the admitted carry a forced singular fibre, with 81 of
type III, 194 of IV, 69 of I₀*, 55 of II and 14 of IV* (`tight8_types`). Two engineering facts, neither a soundness matter:
the data file is 3.5 MB, so it is split into blocks of 12 fans (a block of 80 exceeded Lean's default elaboration limit of 200 000
heartbeats, which was left unchanged), and a single kernel check of all 664 fans was killed for memory (exit 137, after 1 477 s),
so `tight8_ok` is proved in eight modules of 84 fans each (66–101 s apiece), chained by imports so that Lake builds them one after the
other, and assembled with `List.forall_mem_append`. Gates: eight data files regenerate identically; `lake build` 0 (42 jobs); no
`sorry` 0; axiom audit 0, **73 theorems audited, 0 failing**; lock 0.

**What this fifth step does not certify.**
- **The 3 563 eight-ray and 341 seven-ray fans that the first oracle certified are not in Lean** (their
  verdicts are Python's, tier B). With the 53 fans of at most 6 rays and the 682 above, Lean now covers 735 of the 4 639 fans.
- **The generated set is still not a classification** of smooth complete toric threefolds with that
  many rays.
- The regularity is observed on 4 639 fans and proved in Lean on 108 only.

## 10. Sixth step (VF-J4f): every generated fan in Lean

On the owner's "va y flux et certification" (2026-11-30). The 341 seven-ray and 3 563 eight-ray fans that the first oracle certified now have Lean data and
proofs too, so **Lean covers all 4 639 generated fans**: 53 with at most 6 rays (VF-J4d), 359 with 7 rays (18 by cuts, 341 by the first oracle's single bounds),
4 227 with 8 rays (664 by cuts, 3 563 by single bounds). `ToricRayDefs`, `ToricRay{7,8}{Data,Statements,Proofs}` and `ToricRay{7,8}ProofsG*` (generator `generators/toric_rays.py`).
Per size, four theorems: the count; every fan, stratum certificate, leading-coefficient examination and verdict checks (`Base.rayOK`); the admitted count (273 of 341;
2 198 of 3 563); and the types (80 and 917 admitted fans with a forced singular fibre; III 14 / 160, IV 40 / 393, I₀\* 22 / 295, II 0 / 5, IV\* 4 / 86). The data is
12.7 MB, in blocks of 12 fans, with one proof module per 84 fans (5 + 43 modules chained by imports so that Lake builds them one after the other; 69 minutes in all, no memory failure).
Gates: eleven data files regenerate identically; `lake build` 0; no `sorry` 0; axiom audit 0; lock 0. **Negative controls for these files were run on 2026-11-30: each of the four mutations makes `lake build` exit 1, and the `sorry` control goes red** (`VF_J5_REPORT.md` §3 has the command and the limit of what the run shows).

**Not in Lean for these fans:** intersection numbers (so c₁³ and the smoothness flag of the 85 + 343 smooth-flagged seven- and eight-ray fans remain Python's), and completeness of
the generated list. The statements of this step are new: the owner's review of 2026-11-30 (VF-D12) covers the statements frozen before them.

## 11. Reproduce

    python3 vacua_filter/generators/toric_bases.py
    python3 vacua_filter/generators/toric_intersections.py
    python3 vacua_filter/generators/toric_blowups.py --max-rays 8
    python3 vacua_filter/generators/toric_survey.py --max-rays 8 --workers 4 --emit      # about 11 minutes
    python3 vacua_filter/generators/toric_tight.py --selftest
    python3 vacua_filter/generators/toric_tight.py --consistency 300 --workers 2
    python3 vacua_filter/generators/toric_tight.py --refused --workers 4 --emit          # the 682 refused fans
    python3 vacua_filter/generators/toric_rays.py --emit-lean --workers 4                # the 3 904 other 7- and 8-ray fans, as Lean
    python3 vacua_filter/tools/lean_gate.py
    python3 vacua_filter/tools/lean_gate.py --negative-control

---
Generated-by: Claude (Fable 5.2), with one reading agent | Verified-by: the gates above; the
comparison with the published list for P¹-bundles over P² | Reviewed-by: N (producer = verifier;
statements not yet reviewed by the owner)
