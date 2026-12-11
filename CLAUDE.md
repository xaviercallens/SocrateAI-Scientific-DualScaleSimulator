# CLAUDE.md — DualScaleSimulator

## Plan de travail en cours (décembre 2026)

Avant toute tâche, lis `docs/RAPPORT_CLAUDE_CODE_2026-12.md` (version du 4 décembre 2026). Il fixe les priorités P0 à P3, la décision sur le sélecteur K3 (section 1 bis : X₃ retenu, X₄ en contrôle, Fricke en repli) et les prompts par agent (section 3).

*(Note datée 2026-12-11, ajoutée sur autorisation du propriétaire ; rien n'est effacé ci-dessus.)* **Le repli de Fricke est
activé.**
- Le propriétaire a lu la condition 2 de son niveau 1 comme les portes dures C1/C2/C3b/T3 (D49′). X₄ les passe toutes, comme X₃ :
  le niveau 1 échoue.
- Points du repli :
  - cooper_s7, points fixes de W₇ : z = 1/27 (D₀ = −28) et z = −1 (D₀ = −7), les deux, sans départage (D51′) ;
  - cooper_s10, point fixe de W₁₀ : z = 1/16 (D₀ = −40).
- X₃ et X₄ restent les choix calculés par C6, mais X₃ n'est plus « retenu ».
- Rien n'est lançable sur ces points : le gabarit Arm V / Arm P / Arm 0 reste non posable.
- Aucune lecture physique.

Sources dans K3-DarkMatter : `briefs/T0_DECISIONS_2026_12_11_STREAM2.md`, `briefs/STREAM2_SEL_L1_FALLBACK_ACTIVATION_2026_12_11.md`,
`data/certificates/SEL_L1_CONDITION2_HARD_GATES.json`. Voir aussi la note datée à la fin de la section 1 bis du rapport et
celle de `ROADMAP.md` (« Decision on the K3 selector »).

Règles qui s'appliquent à toute session :

- Tiers A / As / L / C / X sur chaque affirmation ; aucun agent ne promeut seul une affirmation d'un tier à un autre.
- Énoncés gelés dans `Statements.lean` ; l'agent ne fournit que preuves, certificats et contrôles.
- Axiomes autorisés : propext, Classical.choice, Quot.sound. Pas de sorry, pas d'axiom.
- Un contrôle négatif et un contrôle positif par module ; une section « Ce que ce module ne prouve pas » dans chaque README.
- Pré-enregistrement sous tag git avant toute expérience numérique.
- Quarantaine : α′ = ℓ_P c/H₀, énergie noire holographique avec L = c/H, identification fluide ↔ K3, M₂₄ comme sélecteur, verrou 27720.

Ordre de démarrage : tâches P0 en Lean d'abord. Le test des rapports de charges (point 8) reste bloqué tant que les conventions de cadre de dualité ne sont pas vérifiées.
