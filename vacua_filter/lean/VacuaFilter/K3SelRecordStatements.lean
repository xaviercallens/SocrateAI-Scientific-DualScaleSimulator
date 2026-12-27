/-
Vacua filter, Layer F -- STATEMENTS of the K3-SEL-F1 flux-row record, over the certified list `fluxRows` (VF-J3).

K3-SEL-F1 record (owner decision 2026-12-07: certificates only, never scored). A record, never a gate; no ranking, no selection claim; Stream 2 ledger item 14 applies (the census's base-rate block is part of any citation). New statements, not reviewed by the owner.

Status 2026-12-07: written by a subagent of the session (Claude, Fable 5.2). The frozen files of VF-J3 (`K3K3Defs.lean`,
`K3K3Data.lean`, `K3K3Statements.lean`) are imported and not edited. This file and `K3SelRecordProofs.lean` are NOT in the lock
(`FROZEN.json`): adding them needs an edit of `tools/check_frozen.py`, which is itself under the lock (see `K3_SEL_F1_REPORT.md` §4).

What a proof certifies (tier A): arithmetic facts about the 56 listed rows -- which flux values the rows with both forms (1,1,1)
carry, which the rows with both forms (1,0,1) carry, the smallest flux value and the row that has it, the number of rows per flux
value, and the same reading for each of the 19 reduced forms of discriminant at most 24 found in a stated box.
What it does NOT certify:
  * anything beyond VF-J3: the completeness of the 56 rows stays tier B (`tools/k3k3_census.py`), and that a witness matrix is a
    supersymmetric flux stays tier L;
  * that the box of `k3selBox` contains every reduced form with D ≤ 24. The argument is three lines (reduced gives 3a² ≤ D, so
    a ≤ 2; |b| ≤ a; c = (D + b²)/(4a) ≤ 7) and is not checked by the kernel;
  * that (1,1,1) or (1,0,1) is the transcendental lattice of any particular K3 surface, or that either is preferred, selected or
    ranked by anything. The base-rate statements below are part of the record: every one of the 19 classes occurs in some row,
    and every one has a row with itself whose smallest flux value is its own discriminant.
-/
import VacuaFilter.K3K3Statements

namespace VacuaFilter

/-- The form (1,1,1), discriminant 3. -/
def k3selX3 : Form := ⟨1, 1, 1⟩

/-- The form (1,0,1), discriminant 4. -/
def k3selX4 : Form := ⟨1, 0, 1⟩

/-- A row is diagonal on `q`: both forms are `q`, as listed or after the simultaneous conjugation under which the
    listed pair is the canonical one (`FluxRow.canonical`). For (1,1,1) and (1,0,1) conjugation changes nothing. -/
def FluxRow.diagOn (r : FluxRow) (q : Form) : Bool :=
  (r.q1 == q && r.q2 == q) || (r.q1.conj == q && r.q2.conj == q)

/-- `q` is a factor of the row, in either position, as listed or after simultaneous conjugation. -/
def FluxRow.hasFactor (r : FluxRow) (q : Form) : Bool :=
  r.q1 == q || r.q2 == q || r.q1.conj == q || r.q2.conj == q

/-- `q` is a factor of the row exactly as listed (no conjugation). -/
def FluxRow.hasFactorListed (r : FluxRow) (q : Form) : Bool := r.q1 == q || r.q2 == q

/-- The flux values of the rows diagonal on `q`, in the order of the list (which is by flux). -/
def k3selDiagFluxes (q : Form) : List Nat := (fluxRows.filter fun r => r.diagOn q).map FluxRow.flux

/-- The number of listed rows with flux value n, for n = 0, …, 24. -/
def k3selRowsPerFlux : List Nat := (List.range 25).map fun n => (fluxRows.filter fun r => r.flux == n).length

/-- The box 0 ≤ a ≤ 3, −4 ≤ b ≤ 4, 0 ≤ c ≤ 8. -/
def k3selBox : List Form :=
  (List.range 4).flatMap fun (a : Nat) => (List.range 9).flatMap fun (b : Nat) => (List.range 9).map fun (c : Nat) =>
    (⟨(a : Int), (b : Int) - 4, (c : Int)⟩ : Form)

/-- The reduced forms of the box with discriminant at most 24. -/
def k3selClasses : List Form := k3selBox.filter fun q => q.reduced && decide (q.disc ≤ 24)

namespace Stmt

/-- (a) The rows with both forms (1,1,1) carry the flux values 3, 9, 12, 21. -/
def k3sel_x3_diagonal_fluxes : Prop :=
  (fluxRows.filter fun r => r.q1 == k3selX3 && r.q2 == k3selX3).map FluxRow.flux = [3, 9, 12, 21]

/-- (b) The rows with both forms (1,0,1) carry the flux values 4, 8, 16, 20. -/
def k3sel_x4_diagonal_fluxes : Prop :=
  (fluxRows.filter fun r => r.q1 == k3selX4 && r.q2 == k3selX4).map FluxRow.flux = [4, 8, 16, 20]

/-- (c) No listed row has a flux value below 3, and exactly one row has 3: (1,1,1) with (1,1,1). -/
def k3sel_min_flux : Prop :=
  (∀ r ∈ fluxRows, 3 ≤ r.flux)
    ∧ (fluxRows.filter fun r => r.flux == 3).map FluxRow.key = [(3, k3selX3, k3selX3)]

/-- (c) Rows per flux value, n = 0, …, 24. -/
def k3sel_rows_per_flux : Prop :=
  k3selRowsPerFlux = [0, 0, 0, 1, 1, 0, 1, 1, 3, 2, 0, 1, 6, 0, 2, 3, 8, 0, 3, 1, 4, 3, 1, 2, 13]

/-- Base rate, 1: the reduced forms with D ≤ 24 in the box are these 19. -/
def k3sel_classes : Prop :=
  k3selClasses =
    [⟨1, 0, 1⟩, ⟨1, 0, 2⟩, ⟨1, 0, 3⟩, ⟨1, 0, 4⟩, ⟨1, 0, 5⟩, ⟨1, 0, 6⟩,
     ⟨1, 1, 1⟩, ⟨1, 1, 2⟩, ⟨1, 1, 3⟩, ⟨1, 1, 4⟩, ⟨1, 1, 5⟩, ⟨1, 1, 6⟩,
     ⟨2, -1, 3⟩, ⟨2, 0, 2⟩, ⟨2, 0, 3⟩, ⟨2, 1, 2⟩, ⟨2, 1, 3⟩, ⟨2, 2, 2⟩, ⟨2, 2, 3⟩]

/-- Base rate, 2: all 19 occur as a factor of some row (up to simultaneous conjugation); as listed, 18 do, and the one
    that does not is (2,1,3), whose conjugate (2,−1,3) is listed. -/
def k3sel_base_rate : Prop :=
  k3selClasses.length = 19
    ∧ (k3selClasses.filter fun q => !(fluxRows.any fun r => r.hasFactor q)) = []
    ∧ (k3selClasses.filter fun q => !(fluxRows.any fun r => r.hasFactorListed q)) = [⟨2, 1, 3⟩]

/-- Base rate, 3: the flux values of the diagonal rows of each of the 19 classes. (a) and (b) are two lines of this table. -/
def k3sel_diagonal_fluxes_all_classes : Prop :=
  k3selClasses.map (fun q => (q, k3selDiagFluxes q)) =
    [(⟨1, 0, 1⟩, [4, 8, 16, 20]), (⟨1, 0, 2⟩, [8, 16, 24]), (⟨1, 0, 3⟩, [12]), (⟨1, 0, 4⟩, [16]), (⟨1, 0, 5⟩, [20]),
     (⟨1, 0, 6⟩, [24]), (⟨1, 1, 1⟩, [3, 9, 12, 21]), (⟨1, 1, 2⟩, [7, 14]), (⟨1, 1, 3⟩, [11]), (⟨1, 1, 4⟩, [15]),
     (⟨1, 1, 5⟩, [19]), (⟨1, 1, 6⟩, [23]), (⟨2, -1, 3⟩, [23]), (⟨2, 0, 2⟩, [16]), (⟨2, 0, 3⟩, [24]), (⟨2, 1, 2⟩, [15]),
     (⟨2, 1, 3⟩, [23]), (⟨2, 2, 2⟩, [12]), (⟨2, 2, 3⟩, [20])]

/-- Base rate, 4: for each of the 19 classes, the smallest flux value of a diagonal row is the discriminant of the class.
    So the 3 of (c) is the smallest discriminant, 3, read through this rule. -/
def k3sel_diagonal_first_is_disc : Prop :=
  ∀ q ∈ k3selClasses, (k3selDiagFluxes q).head? = some q.disc.toNat

/-- Base rate, 5: the number of rows in which each class is a factor (up to simultaneous conjugation). A row with two
    different factors is counted once for each, so the column does not add up to 56. -/
def k3sel_rows_per_class : Prop :=
  k3selClasses.map (fun q => (q, (fluxRows.filter fun r => r.hasFactor q).length)) =
    [(⟨1, 0, 1⟩, 12), (⟨1, 0, 2⟩, 5), (⟨1, 0, 3⟩, 4), (⟨1, 0, 4⟩, 2), (⟨1, 0, 5⟩, 1), (⟨1, 0, 6⟩, 1), (⟨1, 1, 1⟩, 15),
     (⟨1, 1, 2⟩, 4), (⟨1, 1, 3⟩, 2), (⟨1, 1, 4⟩, 1), (⟨1, 1, 5⟩, 1), (⟨1, 1, 6⟩, 1), (⟨2, -1, 3⟩, 1), (⟨2, 0, 2⟩, 4),
     (⟨2, 0, 3⟩, 1), (⟨2, 1, 2⟩, 1), (⟨2, 1, 3⟩, 1), (⟨2, 2, 2⟩, 7), (⟨2, 2, 3⟩, 1)]

/-- Positive control: the rows-per-flux list agrees with three frozen statements of VF-J3 -- it adds up to 56
    (`flux_rows_count`), it has 13 at 24 (`flux_24_count`), and its zeros among 1, …, 24 are 1, 2, 5, 10, 13, 17
    (`flux_values_absent`). -/
def k3sel_control_agrees_with_frozen : Prop :=
  k3selRowsPerFlux.sum = 56 ∧ k3selRowsPerFlux.getD 24 0 = 13
    ∧ (List.range 25).filter (fun n => decide (0 < n) && k3selRowsPerFlux.getD n 1 == 0) = [1, 2, 5, 10, 13, 17]

/-- Positive control: the first listed row is the row of (c). -/
def k3sel_control_first_row : Prop := fluxRows.head?.map FluxRow.key = some (3, k3selX3, k3selX3)

/-- Negative control (a wrong list, refuted): the rows with both forms (1,1,1) do NOT carry the list of (1,0,1). -/
def k3sel_control_x3_list_is_not_x4_list : Prop :=
  ¬ ((fluxRows.filter fun r => r.q1 == k3selX3 && r.q2 == k3selX3).map FluxRow.flux = [4, 8, 16, 20])

/-- Negative control (a wrong list, refuted): (a) with its last entry moved to the tadpole bound, 24 for 21, is false. -/
def k3sel_control_x3_list_is_not_3_9_12_24 : Prop :=
  ¬ ((fluxRows.filter fun r => r.q1 == k3selX3 && r.q2 == k3selX3).map FluxRow.flux = [3, 9, 12, 24])

/-- Negative control (a wrong row, refuted): the row with flux value 3 is NOT (1,0,1) with (1,0,1). -/
def k3sel_control_min_row_is_not_x4 : Prop :=
  ¬ ((fluxRows.filter fun r => r.flux == 3).map FluxRow.key = [(3, k3selX4, k3selX4)])

end Stmt
end VacuaFilter
