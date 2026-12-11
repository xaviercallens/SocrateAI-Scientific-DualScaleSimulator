# Rapport Claude Code — Évolution du programme SocrateAI après la veille de décembre 2026

Destinataires : agents Claude Code des dépôts Agora-LeanMaster, QuantumFluids, DualScale-LeanProposal et LeanFlow. Cadrage : Xavier Callens. Rédigé avec Claude le 2 décembre 2026, mis à jour le 4 décembre 2026. Statut : plan de travail, Tier C dans son ensemble. Ce rapport complète le mémo « Chandrasekaran × SocrateAI » déjà publié ; en cas de conflit, le mémo et les règles Elenchus priment.

## 0. Règles d'engagement (inchangées)

- Chaque affirmation porte un tier : A (noyau Lean et rejeu nanoda), As (sans rejeu), L (littérature épinglée par fichier et lignes), C (raisonnement d'agent), X (calcul flottant). Aucun agent ne promeut seul une affirmation d'un tier à un autre.
- Les énoncés sont gelés dans `Statements.lean`. L'agent fournit preuves, certificats et contrôles, jamais de nouvel énoncé sans validation humaine.
- Axiomes autorisés : propext, Classical.choice, Quot.sound. Pas de sorry, pas d'axiom. native_decide est étiqueté à part.
- Un contrôle négatif et un contrôle positif par module. Une section « Ce que ce module ne prouve pas » dans chaque README.
- Pré-enregistrement sous tag git avant toute expérience numérique.
- Toute référence de ce rapport doit être ouverte et épinglée dans `papers/foundations/` avant d'être citée dans un livrable.
- Quarantaine maintenue : α′ = ℓ_P c/H₀, énergie noire holographique avec L = c/H, identification fluide ↔ K3, M₂₄ comme sélecteur, verrou 27720, toute prétention de « première formalisation ».

## 1. Ce que la veille a trouvé

### 1.1 Écosystème Lean pour la physique

- PhysLean est devenu Physlib (physlib.io), projet communautaire qui regroupe aussi Lean-QuantumInfo, avec un rapport mensuel automatique. Lean4PHYS (ICLR 2026) et PhysProver (arXiv 2601.15737) visent le raisonnement automatique en physique formelle.
- Conséquence : avant de créer un module de physique, vérifier qu'il n'existe pas déjà dans Physlib. Envisager de reverser à Physlib les modules génériques (chaîne d'enroulement U(1), barrière XY, focalisation scalaire).

### 1.2 Corrections logarithmiques de l'entropie des trous noirs

- Banerjee, Gupta, Sen (arXiv 1005.3044) et Banerjee, Gupta, Mandal, Sen (arXiv 1106.0080) : pour les trous noirs quart-BPS en N = 4, la correction logarithmique macroscopique est nulle et concorde avec le comptage microscopique.
- Saha, Sen, Shanmugapriya (arXiv 2605.30417, mai 2026) : termes en logarithme du rapport des charges, quand les charges électriques dominent les magnétiques. Accord parfait avec le microscopique en N = 4 et N = 8, à condition d'utiliser une coupure à l'échelle des cordes, une mesure dépendant du dilaton, la 2-forme de Kalb–Ramond et l'ensemble microcanonique. Côté microscopique, ils comparent à Dijkgraaf–Verlinde–Verlinde et David–Jatkar–Sen, c'est-à-dire exactement le système du chapitre 40.
- Piège de convention : Sen (arXiv 2606.17149) signale que son résultat N = 4 diffère de celui de 2605.30417 parce qu'il travaille dans un autre cadre de dualité, où un grand rapport des charges ne correspond pas au même régime. Le coefficient exact de 2605.30417 n'a pas encore été lu dans le texte intégral.

### 1.3 Briques Lean pour les formes modulaires

- Bibliothèque de q-séries formalisées (arXiv 2607.01544) : produit triple de Jacobi, lemme de Bailey, identités de Rogers–Ramanujan, avec des primitives réutilisables.
- Dépôt morley-smith-formal : séries thêta de réseaux pairs unimodulaires en tout degré, convergence, holomorphie et loi de transformation symplectique, vérifiés avec Comparator.
- ModularFormsKB de Jonathan Hanke (modular-forms-lean) : écrit par Claude sous direction humaine, vérifié par le noyau. Modèle de méthode identique au nôtre.
- Tau Ceti : feuille de route des formes de Siegel ; les modules thêta et Jacobi ne sont pas encore à la version épinglée. Créneau ouvert.

### 1.4 Laboratoire : bruit à la transition supraconducteur-isolant

- Radiométrie micro-ondes d'un réseau Josephson hybride quantique-critique (arXiv 2409.09835, Physical Review Applied 2026) : teste la prédiction d'un bruit hors équilibre décrit par une température effective dont la loi en tension est fixée par l'exposant critique dynamique.
- Littérature de l'auto-dualité à la transition dans les films d'oxyde d'indium (arXiv 1504.08115) et des superisolants comme phase BKT de charge.
- Conséquence : le test « au second moment » de l'hypothèse dual-scale locale a désormais un banc expérimental existant et des interlocuteurs identifiables.

## 1 bis. Décision sur le sélecteur K3 (prise par Xavier, décembre 2026)

Le programme retient le sélecteur attracteur : la quantité minimisée est le discriminant de la forme des charges sous la condition de positivité. Il sélectionne le plus petit trou noir, X₃ = Inose(Eω × Eω), à D = −3, τ = ω, avec T = A₂.

- Raison : cohérent avec la thèse du programme, « la dualité réétiquette, le secteur est la cause ». Ce sont les charges qui fixent la géométrie.
- Bras de contrôle : X₄ = Inose(Eᵢ × Eᵢ), à D = −4, τ = i, évalué en parallèle selon le gabarit Arm V / Arm P / Arm 0 de la revue K3.
- Solution de repli : le sélecteur symétrique (point fixe de Fricke sur le module de période K3). Xavier le juge élégant mais plus difficile, et ambigu dès N = 7, où W₇ a deux points fixes. Il n'est activé que si le sélecteur attracteur échoue à son contrôle apparié ; ce critère d'échec est à pré-enregistrer dans `SELECTOR.md`.
- Conséquence : le point 5 (P1) peut démarrer. L'agent rédige `SELECTOR.md` avec cette décision, le soumet à Xavier pour gel, puis lance les calculs.

> **Note datée 2026-12-11** (ajoutée sur autorisation du propriétaire ; rien n'est effacé ci-dessus).
>
> Le critère d'échec est gelé dans `SELECTOR.md` de K3-DarkMatter (tag `selector-freeze-2026-12-09`). Le 2026-12-11, Xavier a lu
> la condition 2 de son niveau 1 comme les portes dures C1/C2/C3b/T3 (D49′). X₄ les passe toutes, comme X₃ : la condition est
> réalisée, le niveau 1 échoue, et **la solution de repli est activée**. Elle nomme :
> - cooper_s7 aux points fixes de W₇, z = 1/27 (D₀ = −28) et z = −1 (D₀ = −7), tous deux, sans départage (D51′, choix de Xavier) ;
> - cooper_s10 au point fixe de W₁₀, z = 1/16 (D₀ = −40).
>
> Sous cette lecture, aucun état des certificats ne laisse le choix attracteur debout ; c'est consigné dans le certificat.
>
> Aucun calcul n'est lançable sur ces points : le gabarit Arm V / Arm P / Arm 0 reste non posable, faute d'observable en un point
> CM. La recherche d'une couche T (option A1, quatre parties) n'a trouvé aucun candidat parmi les 33 sources lues.
>
> Sources (K3-DarkMatter) : `briefs/T0_DECISIONS_2026_12_11_STREAM2.md`, `briefs/STREAM2_SEL_L1_FALLBACK_ACTIVATION_2026_12_11.md`,
> `data/certificates/SEL_L1_CONDITION2_HARD_GATES.json`, `briefs/STREAM2_LAYER_T_V1_SCOUTING_2026_12_10.md`.

## 2. Paquets de travail

### P0 — à lancer tout de suite

1. WP1 du mémo : chaîne arithmétique du coefficient logarithmique de Chandrasekaran (257/302 donne 106/45), en Lean, avec contrôle négatif.
2. WP4 du mémo : unicité de l'état par densité, transformant la question ouverte §7.2 en une seule hypothèse nommée.
3. D2 du mémo : noyau de l'hypothèse dual-scale locale, avec (a) transition unique à √(aL), (b) observable invariante fonction de |log(ℓ/s)|, (c) au point auto-dual, S_XX = S_X̃X̃.
4. Nouveau, veille Physlib : inventaire des modules existants de Physlib qui recouvrent nos modules ; tableau « doublon, complémentaire, absent ». Livrable : `docs/PHYSLIB_OVERLAP.md`. Aucun code.

### P1 — à lancer, sélecteur K3 décidé (section 1 bis)

5. D3 du mémo : `SELECTOR.md` gelé par Xavier, puis énumération des points fixes de W_N et arithmétique de Gauss–Bonnet pour Γ₀(7)+7 et Γ₀(10)+.
6. WP2 et WP5 du mémo : focalisation scalaire et produit d'intrication en dimension finie.
7. Nouveau, pont q-séries : réécrire les séries tronquées du chapitre 40 (1/Φ₁₀, nombres de Göttsche, comptages immortels) au-dessus des primitives de la bibliothèque de q-séries, pour que les identités de produit soient des théorèmes et non des listes d'entiers. Commencer par le produit triple de Jacobi et l'identité ∏(1 − pʳ)⁻²⁴ ↦ 1, 24, 324, 3200.

### P2 — expériences pré-enregistrées

8. Nouveau, test des rapports de charges : (a) agent lecteur, extraire du PDF de arXiv 2605.30417 la formule exacte du terme en logarithme du rapport des charges pour N = 4, avec ses conventions ; (b) agent calcul, étendre les comptages immortels m = 1 bien au-delà de l'ordre 3 (exercice 40.8), en arithmétique exacte ; (c) pré-enregistrer un ajustement de log d − π√|D| contre log(rapport des charges). Kill rule : si les conventions de charges ne sont pas dans le même cadre de dualité que l'article, verdict « non comparable », sans ajustement. Si la plage atteignable n'est pas asymptotique, verdict « non concluant ».
9. WP6 du mémo : réplication numérique de l'annexe C.4 de Chandrasekaran sous doublement de N.
10. Addendum à « When does self-duality cause physics? » : cas G1 (aire du coin) et G2 (topologie spatiale, état nul) avec la taxonomie fixée.

### P3 — ouverture et restitution

11. Pré-enregistrement de 2 pages pour l'expérience E2 (bruit à la transition supraconducteur-isolant), formulé pour un groupe de radiométrie micro-ondes : bras V paire duale, bras P paire non duale à résistance appariée, bras 0 point générique. Aucun nombre revendiqué avant mesure.
12. Restitution à Chandrasekaran (WP7 du mémo) et question bien posée aux auteurs de 2605.30417 sur le cadre de dualité, une fois les points 1, 2 et 8a terminés.
13. Contribution possible à Tau Ceti ou Physlib : modules thêta et Jacobi manquants, seulement si l'inventaire du point 4 montre un vrai trou.

## 2 bis. Piste E3 (circuit auto-dual) et recommandations

Les marches de Shapiro duales (paliers de courant I = 2nef) ont déjà été observées par les groupes de PTB-Braunschweig, du CNRS-Grenoble et de Royal Holloway, avec une forme imparfaite à cause du bruit mais des centres de marche à la bonne position (arXiv 2605.14080). Un modèle récent montre que les marches duales dominent à basse fréquence et faible puissance micro-ondes, les marches classiques dans la limite opposée, avec un seul paramètre qui pilote le passage de l'une à l'autre (Phys. Rev. B, « Conventional and dual Shapiro steps in small Josephson junctions »).

- Pour E3 : utiliser ce paramètre de passage comme axe du bras de contrôle, avec les régimes dual et non dual comparés à énergie micro-ondes égale. À pré-enregistrer avec E2.
- Contact expérimental : un seul groupe à la fois, en commençant par le CNRS-Grenoble, proche de l'Institut Néel.

Recommandations transverses :

1. Lancer d'abord toutes les tâches P0 en Lean : rapides, sans risque, elles donnent du crédit au reste du programme.
2. Garder le point 8 (test des rapports de charges) bloqué tant que l'agent Lecteur n'a pas vérifié que nos conventions de charges sont dans le même cadre de dualité que arXiv 2605.30417.
3. Épingler les références de cette section avant toute citation.

## 2 ter. Hypothèse dual-scale : le test « qu'est-ce qui se condense ? »

Règle de travail (Tier C, décidée avec Xavier) : un point auto-dual sous ℓ ↦ aL/ℓ ne force une transition à √(aL) que si les deux côtés condensent deux objets duaux différents (ordre et désordre, position et impulsion, paires de Cooper et vortex). Si les deux côtés sont la même théorie réétiquetée, comme le boson compact, le point auto-dual n'est pas spécial.

Énoncé Lean à geler (Tier A visé) :

```lean
theorem forced_transition_at_geometric_mean {a L : ℝ} (ha : 0 < a) (hL : 0 < L)
    (φ : ℝ → Bool)
    (hmono : ∀ x y, 0 < x → x ≤ y → φ x ≤ φ y)
    (hswap : ∀ ℓ, 0 < ℓ → ℓ ≠ Real.sqrt (a * L) → φ (a * L / ℓ) = !φ ℓ) :
    (∀ ℓ, 0 < ℓ → ℓ < Real.sqrt (a * L) → φ ℓ = false) ∧
    (∀ ℓ, Real.sqrt (a * L) < ℓ → φ ℓ = true)
-- Contrôle négatif : remplacer hswap par φ (a*L/ℓ) = φ ℓ (côtés équivalents) ;
-- φ constante le satisfait, aucune transition n'est forcée.
```

Cas d'étalonnage, contrôle positif : modèle d'Aubry–André, dualité position ↔ impulsion au point λ = 2J, transition étendu → localisé observée avec atomes ultrafroids (Roati et al. 2008) et réseaux photoniques (Lahini et al., arXiv 0807.2845) ; longueur de localisation l = 1/ln(λ/2J), divergente au point auto-dual.

Trois tests à pré-enregistrer :

1. Contrôle négatif : un système à symétrie d'échange d'échelles dont les deux côtés sont la même phase. Prédiction : rien au point auto-dual.
2. Test de déplacement : variantes d'Aubry–André à bord de mobilité, où la dualité exacte est brisée. Prédiction : la transition suit la condition de dualité généralisée, pas λ = 2J.
3. Test au second moment : largeur en position d'un côté contre largeur en impulsion de l'autre, à |log(λ/2J)| égal. Les données photoniques de Lahini ne donnent que la position ; la mesure en impulsion est à demander aux groupes.

Autres cas candidats (à épingler) :

- Chaîne d'Ising en champ transverse : la dualité de Kramers–Wannier protège la criticité et fixe la position de la transition (arXiv 2605.24086). Ordre et désordre s'échangent, donc transition forcée prédite. Contrôle positif quantique.
- Signature quantitative : échelle en taille finie au point critique auto-dual (Zhang et Ding, arXiv 1910.12538). Prédiction chiffrée sans paramètre libre, au-delà des moyennes.
- Cas hors équilibre : chaînes d'Ising mesurées selon une séquence de Fibonacci (arXiv 2605.24086) et criticité auto-duale induite par la décohérence (arXiv 2502.14034). Pour vérifier que la règle tient hors équilibre.
- Contrôle négatif encore manquant côté expérience : boson compact sur le papier ; candidat réel, films supraconducteurs sur la ligne BKT, à instruire.

Protocole garage (E0, analogue classique, Tier X expérimental) : chaîne de pendules couplés par ressorts, longueurs réglées selon une modulation d'Aubry–André, suivie par caméra Pi et OpenCV. Avantage décisif : on mesure la forme de chaque mode, donc la largeur en position et, par transformée de Fourier, la largeur en impulsion. C'est le test au second moment absent des données publiées. Bras V : modulation quasi périodique ; bras P : désordre aléatoire de même variance (Anderson, sans dualité) ; bras 0 : chaîne uniforme. Prédiction pré-enregistrée : transition à λ = 2J pour le bras V seulement, et IPR_x(λ) = IPR_k(4J²/λ). Limite : l'expérience teste la mathématique de la dualité et la règle « qu'est-ce qui se condense », pas la physique quantique. Détails, matériel et code : document « Préparation expérimentale E0 ».

## 2 quater. Trois nouveaux contrôles positifs (veille du 4 décembre 2026)

Trois résultats récents vont dans le sens de la règle « qu'est-ce qui se condense ? ». Ce sont des contrôles positifs, pas des preuves de la double échelle. Les résultats eux-mêmes sont Tier L ; leur lecture par la règle est Tier C.

| Résultat | Ce qui s'échange au point auto-dual | Usage pour le programme | Tâche agent |
| --- | --- | --- | --- |
| Cartes planaires de Fortuin–Kasteleyn : le point auto-dual est critique ([arXiv:2512.05867](https://arxiv.org/abs/2512.05867)) | Amas et amas duaux. Au point auto-dual, la taille des amas décroît en loi de puissance ; ailleurs, elle décroît exponentiellement (transition nette). | Contrôle positif rigoureux : c'est déjà un théorème. | Agent Lean : formaliser le point fixe de la dualité FK (énoncé ci-dessous, Tier A). La criticité elle-même reste Tier L. |
| Transitions de Higgs auto-duales du code torique, Ji, Lanzetta, Zhou et Wang ([arXiv:2601.20945](https://arxiv.org/abs/2601.20945)) | Condensation des charges électriques e contre celle des flux magnétiques m. Le long de la ligne auto-duale, l'ordre topologique disparaît et la symétrie e ↔ m est brisée spontanément. | Contrôle positif quantique, du type Ising. Nuance : ici la transition brise la dualité, elle ne se contente pas d'être localisée par elle. | Agent Critère : classer ce cas avec la taxonomie fixée de `sector_thesis`, sans nouvelle catégorie ; si aucune ne convient, verdict « question ouverte ». |
| Théorie de jauge S₃ auto-duale en 2+1 dimensions ([arXiv:2608.05294](https://arxiv.org/abs/2608.05294)) | Dualité géométrique plutôt que locale : une translation d'une demi-maille (½, ½) échange deux types de sites. | Banc numérique possible pour le test au second moment. | Agent Expé : vérifier dans l'article que le Monte-Carlo quantique est sans problème de signe et si le code est public ; pré-enregistrer le test S_XX = S_X̃X̃, sinon verdict « non concluant ». |

À noter pour la thèse « la dualité réétiquette, le secteur agit » : la preuve de Duminil-Copin et Manolescu de la transition nette des modèles d'amas aléatoires planaires « n'utilise pas l'auto-dualité » ([arXiv:1409.3748](https://arxiv.org/abs/1409.3748)). La dualité situe le point ; le mécanisme de la transition est ailleurs.

Énoncé Lean du point fixe FK. Avec x = p/(1 − p), la dualité FK est x ↦ q/x : c'est exactement la forme ℓ ↦ aL/ℓ de la section 2 ter, avec aL = q.

```lean
/-- Point fixe de la dualité FK : p_sd(q) = √q / (1 + √q). -/
theorem fk_selfdual_point {q p : ℝ} (hq : 0 < q) (hp0 : 0 < p) (hp1 : p < 1)
    (hfix : p / (1 - p) = q / (p / (1 - p))) :
    p = Real.sqrt q / (1 + Real.sqrt q)
-- Contrôle négatif : q = 4, p = 1/2 donne x = 1 et q/x = 4, donc hfix est faux.
```

Ce qui manque toujours : un contrôle négatif réel (deux côtés de même phase) et tout lien avec l'échelle Planck–Hubble. La quarantaine de α′ = ℓ_P c/H₀ reste en vigueur.

## 3. Prompts prêts à coller

Agent Veille : « Lis ce rapport, section 1.1. Parcours physlib.io et le dépôt Physlib. Produis docs/PHYSLIB_OVERLAP.md : pour chacun de nos modules, dis s'il a un équivalent dans Physlib, avec le nom du fichier. N'écris aucun code, ne conclus rien sur la physique. »

Agent Lecteur : « Ouvre le PDF de arXiv 2605.30417. Extrais la formule du terme en logarithme du rapport des charges pour N = 4, ses conventions de charges et son cadre de dualité, avec numéros de page, vers papers/foundations/saha_sen_2026_extracts.md. Compare ces conventions à celles du chapitre 40 et signale tout écart. Ne conclus rien. »

Agent Q-séries : « Section 2, point 7. Importe la bibliothèque de q-séries épinglée, réécris le produit qui donne 1, 24, 324, 3200 comme théorème, avec contrôle négatif. Tier A pour l'arithmétique, rien sur les trous noirs. »

Agent Calcul exact : « Section 2, point 8b. Étends les comptages immortels m = 1 en arithmétique exacte, mesure le temps noyau à chaque ordre, réexamine la garde d'accessibilité. Pas d'ajustement tant que l'agent Lecteur n'a pas validé les conventions. »

Agent Expérience : « Section 2, point 11. Rédige le pré-enregistrement E2 en 2 pages, avec les trois bras, les seuils et la règle d'arrêt, et la déclaration des résultats connus de 2016 et 2022. »

## 4. Ce que ce rapport ne prétend pas

- Aucun accord entre nos comptages et les corrections logarithmiques n'est encore établi : seule la cible est identifiée.
- Aucune expérience n'est revendiquée ; E2 reste un projet de collaboration.
- Les références sont issues d'une recherche web et doivent être épinglées avant citation.
