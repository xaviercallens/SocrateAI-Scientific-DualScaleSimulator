# CLAUDE.md — DualScaleSimulator

## Plan de travail en cours (décembre 2026)

Avant toute tâche, lis `docs/RAPPORT_CLAUDE_CODE_2026-12.md` (version du 4 décembre 2026). Il fixe les priorités P0 à P3, la décision sur le sélecteur K3 (section 1 bis : X₃ retenu, X₄ en contrôle, Fricke en repli) et les prompts par agent (section 3).

Règles qui s'appliquent à toute session :

- Tiers A / As / L / C / X sur chaque affirmation ; aucun agent ne promeut seul une affirmation d'un tier à un autre.
- Énoncés gelés dans `Statements.lean` ; l'agent ne fournit que preuves, certificats et contrôles.
- Axiomes autorisés : propext, Classical.choice, Quot.sound. Pas de sorry, pas d'axiom.
- Un contrôle négatif et un contrôle positif par module ; une section « Ce que ce module ne prouve pas » dans chaque README.
- Pré-enregistrement sous tag git avant toute expérience numérique.
- Quarantaine : α′ = ℓ_P c/H₀, énergie noire holographique avec L = c/H, identification fluide ↔ K3, M₂₄ comme sélecteur, verrou 27720.

Ordre de démarrage : tâches P0 en Lean d'abord. Le test des rapports de charges (point 8) reste bloqué tant que les conventions de cadre de dualité ne sont pas vérifiées.
