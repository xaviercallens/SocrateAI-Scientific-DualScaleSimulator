> **SUPERSEDED (2026-12-07).** Owner decision: no journal submission is under way, so no erratum goes to an editor.
> The public correction is `release/v3.0/CORRECTION_NOTICE.md`, shipped with Zenodo v3.0 and the Hugging Face copy.
> This draft predates manuscript v3.0 and is kept unchanged below as an archive.

# Erratum — "T-duality alone" (`T_duality_Alone.tex`): finalized draft, 2026-12-05

**Statut : PRÊT À RELIRE, NON ENVOYÉ.** Rien n'est envoyé, déposé ni publié. Toute action auprès d'une revue (SciPost, JHEP) ou
de Zenodo demande la confirmation explicite de Xavier. Le texte de l'erratum (§A) est en anglais, comme l'article ; les notes pour
Xavier (§B, §C) sont en français.

Sources (all at Simulator `main` `ba0c0ec` unless stated): `papers/T-dulaity alone/T_duality_Alone.tex` and the PDF committed
with it (`2d32cf2`, 2026-09-21); `submission/COVER_LETTER_SCIPOST.tex` l. 52 and `submission/COVER_LETTER_JHEP.tex` l. 48;
`audit/F6_RETRACTION_BUSCHER_HOLOALG_2026-12-05.md`; CI runs 47503235224 (before) and 47569085605 (after).

## A. Erratum text (proposed)

**Erratum to "T-duality alone" (current repository version; earlier version Zenodo record 22683565).**

1. *Buscher axioms.* The correction notice (tex l. 58) and the abstract state that the local Lean file `proofs/BuscherRules.lean`
   rests on five global axioms, "one of which (`inv_inv`) is internally inconsistent". In fact **all five** axioms (`inv_inv`,
   `buscher_cross_inv`, `buscher_gmunu_inv`, `buscher_Bmunu_inv`, `Phi_inv`) are inconsistent: each quantifies over every type with
   a division, and each is refuted in the Lean kernel by an instance over `Int` or `Nat`, where `1/2 = 0`. Every statement in that
   file that depends on them, including `buscher_involution`, is vacuous. The file has been removed from the build. The narrower,
   kernel-checked fact cited in the text (`tduality_metric_inversion`, LeanMaster `DualScaleStream2`, standard axioms only) is
   unaffected.

2. *Listing 8 (tex ll. 632–649, PDF p. 22), Atiyah–Singer identity for K3.* The listing does not reproduce the repository file.
   It prints the integrals as `Real`-valued and uses `Real.pi^2`; the file `proofs/LeanscratchDB/HoloAlg.lean` declares them over
   a generic `R` together with a further axiom `pi_sq : R`. Because they are declared under `variable {R : Type} [...]`, the
   field-structure instances are dropped and their Lean types are `{R : Type} → R` (for `pi_sq`) and
   `{R : Type} → Type u → R` (for `int_tr_F_wedge_F`, `int_omega_wedge_omega_bar`). Instantiated at the empty type, each derives
   `False`. Independently of this, `gravitino_anomaly_cancellation` is proved by `exact atiyah_singer_k3`, the axiom restated. The
   listing therefore certifies nothing; the Atiyah–Singer constraint on K3 enters the paper as an assumption from the literature
   [Atiyah–Singer], as the text after the listing already says (tex l. 652), and the file has been removed from the build.

3. *Lean counts.* The cover letters state that an axiom audit of the local Lean library reported **83 theorems audited, 5 failing**
   (SciPost l. 52; JHEP l. 48). That count included the theorems of the two files above (1 in `BuscherRules`, 8 in `HoloAlg`;
   the 5 failures were `buscher_involution` and 4 `HoloAlg` theorems). With both files out of the build, the same audit reports
   **15 libraries, 74 theorems audited, all depending only on Lean's standard axioms** (`propext`, `Classical.choice`,
   `Quot.sound`). 83 − 74 = 9 = 1 + 8. As the SciPost letter already says, many of these theorems hold by construction of their own
   definitions rather than by a derivation of the physics they name; passing the audit is not physical verification.

4. *Unaffected.* The numerical simulations, and every statement that does not rest on these two Lean files.

## B. Ce que j'ai vérifié (2026-12-05)

- **Les 8 réfutations, refaites par moi** sur des copies verbatim des énoncés à `ba0c0ec`, avec `lean` seul (pas de Mathlib),
  code de sortie 0. Chaque `#print axioms` ne montre que l'axiome visé :
  - `inv_inv`, `buscher_cross_inv` et `pi_sq` : plus tôt dans la journée, voir le document d'audit F6 ;
  - `buscher_gmunu_inv`, `buscher_Bmunu_inv`, `Phi_inv`, `int_tr_F_wedge_F` et `int_omega_wedge_omega_bar` : fichiers ci-dessous.
- **Producteur ≠ vérificateur.** L'inventaire des axiomes (LeanMaster #11) a signalé les huit ; je les ai refaits indépendamment.
  Personne d'autre n'a relu ces réfutations.
- **Comptes**, lus dans les journaux CI :
  - run 47503235224 (`b6879a8`, avant) : « 17 libraries, 83 theorems audited », FAIL `BuscherRules` 0/1, FAIL `LeanscratchDB.HoloAlg` 4/8 ;
  - run 47569085605 (`ba0c0ec`, après) : « 15 libraries, 74 theorems audited, All theorems are STANDARD ».
- **Écart listing / fichier** : constaté par lecture du tex (l. 637 et 641 : `Real`, `Real.pi^2`) et du fichier (l. 192–204 :
  `variable {R : Type} [...]`, `axiom pi_sq : R`).

Réfutations Buscher (`B3.lean`, sha256 `a0eafdd43c9c9305…`) :

```lean
-- verbatim axiom block from proofs/BuscherRules.lean @ origin/main (ba0c0ec), names prefixed with X_
axiom X_inv_inv {F : Type} [Div F] [OfNat F 1] (x : F) : 1 / (1 / x) = x
axiom X_buscher_cross_inv {F : Type} [Div F] [Neg F] [OfNat F 1] (x y : F) : -(-x / y) / (1 / y) = x
axiom X_buscher_gmunu_inv {F : Type} [Add F] [Sub F] [Mul F] [Div F] [Neg F] [OfNat F 1] (gmunu gmuy gnuy Bmuy Bnuy gyy : F) :
  (gmunu - (gmuy * gnuy - Bmuy * Bnuy) / gyy) - 
  ((-Bmuy / gyy) * (-Bnuy / gyy) - (-gmuy / gyy) * (-gnuy / gyy)) / (1 / gyy) = gmunu
axiom X_buscher_Bmunu_inv {F : Type} [Add F] [Sub F] [Mul F] [Div F] [Neg F] [OfNat F 1] (Bmunu gmuy gnuy Bmuy Bnuy gyy : F) :
  (Bmunu - (gmuy * Bnuy - Bmuy * gnuy) / gyy) - 
  ((-Bmuy / gyy) * (-gnuy / gyy) - (-gmuy / gyy) * (-Bnuy / gyy)) / (1 / gyy) = Bmunu
axiom X_Phi_inv {F : Type} [Sub F] [Div F] [OfNat F 1] (Phi gyy : F) (log : F -> F) :
  (Phi - log gyy) - log (1 / gyy) = Phi

-- buscher_gmunu_inv at Int (1/2 = 0): gmuy = gnuy = gyy = 2, rest 0 → LHS = (0 - 4/2) - (0 - 1)/(1/2) = -2 - 0 = -2 ≠ 0
theorem refute_gmunu : False := by
  have h := X_buscher_gmunu_inv (F := Int) 0 2 2 0 0 2
  revert h; decide
-- buscher_Bmunu_inv at Int: gmuy = Bnuy = gyy = 2, rest 0 → LHS = -2 ≠ 0
theorem refute_Bmunu : False := by
  have h := X_buscher_Bmunu_inv (F := Int) 0 2 0 0 2 2
  revert h; decide
-- Phi_inv with log := fun _ => 1 at Int: (Phi - 1) - 1 = Phi is false for Phi = 0
theorem refute_Phi : False := by
  have h := X_Phi_inv (F := Int) 0 1 (fun _ => 1)
  revert h; decide
#print axioms refute_gmunu
#print axioms refute_Bmunu
#print axioms refute_Phi
```

Réfutations HoloAlg (`H3.lean`, sha256 `a00d97b9faa24d70…`) :

```lean
-- verbatim lines 186-200 of proofs/LeanscratchDB/HoloAlg.lean @ origin/main (ba0c0ec), wrapped in a fresh namespace
namespace H
namespace Phase4_IndexTheorem

universe u

class FieldIndex (R : Type) [Add R] [Sub R] [Mul R] [Div R] [Neg R] [OfNat R 0] [OfNat R 1] [OfNat R 16] [OfNat R 24] : Prop where
  
variable {R : Type} [Add R] [Sub R] [Mul R] [Div R] [Neg R] [OfNat R 0] [OfNat R 1] [OfNat R 16] [OfNat R 24] [FieldIndex R]

axiom K3 : Type u
def euler_char_K3 : R := 24

axiom int_tr_F_wedge_F (X : Type u) : R
axiom int_omega_wedge_omega_bar (X : Type u) : R

axiom pi_sq : R
#check @int_tr_F_wedge_F
#check @int_omega_wedge_omega_bar
#check @pi_sq
theorem refute_trFF : False := (int_tr_F_wedge_F (R := Empty) PUnit.{1}).elim
theorem refute_omega : False := (int_omega_wedge_omega_bar (R := Empty) PUnit.{1}).elim
theorem refute_pi_sq : False := (pi_sq (R := Empty)).elim
#print axioms refute_trFF
#print axioms refute_omega
#print axioms refute_pi_sq
end Phase4_IndexTheorem
end H
```

## C. Décisions qui restent à Xavier

1. Envoyer ou non l'erratum, et à qui : SciPost et JHEP (si les soumissions sont en cours), une nouvelle version Zenodo.
2. ~~Corriger les lettres de couverture et le tex~~ — **fait le 2026-12-06 sur décision de Xavier** (« Fusionner et corriger aussi
   le tex et les lettres ») :
   - le résumé (l. 47) et la note de correction (l. 58) disent maintenant « all five » et mentionnent HoloAlg ;
   - un paragraphe « Correction (2026-12-05) » suit le listing 8 ;
   - les deux lettres portent, après le décompte « 83 », une correction datée.
   Le tex et les deux lettres compilent avec pdflatex (code de sortie 0, aucune erreur dans les journaux), mais seulement dans un
   répertoire temporaire. **Le PDF commité (`2d32cf2`) n'est pas régénéré** : il ne reflète donc pas encore ces corrections.
3. Régénérer le PDF et en faire une nouvelle version Zenodo : décision de Xavier.

---
Generated-by: Claude (Opus 5.5), 2026-12-05 | Verified-by: réfutations Lean refaites par le coordinateur (§B), comptes lus dans
les journaux CI ; pas de relecteur tiers | Reviewed-by: Xavier (en attente)
