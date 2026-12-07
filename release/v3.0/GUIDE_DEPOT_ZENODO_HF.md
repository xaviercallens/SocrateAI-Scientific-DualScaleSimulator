# Guide : déposer la v3.0 sur Zenodo et mettre à jour la copie HF (pour Xavier)

**Rien n'est publié tant que tu ne fais pas les étapes ci-dessous** (Zenodo) ou que tu ne m'as pas dit oui (HF).

## 0. Avant tout
1. Merger la PR #25 du Simulateur (lettres de couverture et nettoyage), puis la PR de cette branche.
2. Sur `main` propre, construire les bundles :
   ```bash
   cd ~/wt-sim-release && git checkout --detach origin/main   # ou ton checkout principal, à jour
   python3 scripts/build_release_v3.py
   ```
   Le script refuse de tourner si l'arbre de travail est modifié. Il écrit dans
   `/mnt/disks/disk-socrateai-local-1/dualscale_release_v3.0/{zenodo,hf}/`, avec un `MANIFEST_SHA256.txt` qui donne le commit.
3. Optionnel : poser le tag `paper-tduality-v3.0` sur ce commit (`git tag -a … && git push origin paper-tduality-v3.0`).

## 1. Zenodo (interface web : cette VM est bloquée par Zenodo, erreur 403)
1. Ouvre https://zenodo.org/records/22683565, puis **« New version »**. Si la version de septembre (2.0.0) a bien été
   publiée, pars de la dernière version (n'importe quelle version du même concept convient).
2. **Fichiers** : supprime les fichiers hérités et téléverse tout le contenu de `…/dualscale_release_v3.0/zenodo/`.
   Comme Zenodo ne garde pas l'arborescence, téléverse `figures/*` à plat ; le tex les cherche dans `figures/`, et le README
   le dit.
3. **Métadonnées** : copie-les depuis `metadata.json` :
   - titre ;
   - version `3.0` ;
   - type preprint ;
   - description (HTML) ;
   - mots-clés ;
   - licence ;
   - identifiants liés : `isNewVersionOf 10.5281/zenodo.22683565`, `isSupplementTo` le dépôt GitHub, `references` LeanMaster v2.2.0.
4. **Date de publication** : le jour du dépôt. Puis « Publish ». Note le nouveau DOI.
5. Donne-moi le DOI : je le mettrai dans le README HF, dans l'article (`T_duality_Alone.tex`, abstract et §Repository) et
   dans les lettres.

## 2. Hugging Face (`callensxavier/leanflow-mechanized-t-duality-k3t2`, public)
- **Ce qui change** :
  - le README est remplacé par `hf/README.md` (titre v3.0, avis de correction en tête) ;
  - les fichiers de la v3.0 sont ajoutés ;
  - les fichiers retirés de l'ancienne version sont supprimés : l'ancien PDF/tex, `lean4_formal_proofs.tar.gz`,
    `rust_stiff_dualscale_simulator.tar.gz`, `tda_mapper_skeleton.json`, `kummer_langevin_summary.json`,
    `vacuum_decay_cdl_summary.json`, `tachyon_condensation_summary.json`, `zenodo_deposit_bundle.zip`.

  L'historique git du dépôt HF les garde, et le nom du dépôt ne change pas.
- **Qui le fait** : moi, avec ton token HF déjà présent sur la VM, **seulement après ton oui explicite**. Je ferai un seul
  commit (`hf upload-large-folder` ou l'API `create_commit`) avec le message « v3.0: replace withdrawn first version, add
  correction notice ».

## 3. Points décidés et points ouverts
- **Licence : décidée le 2026-12-07, Apache-2.0.** Le fichier `LICENSE` est ajouté, et `pyproject.toml` et les en-têtes
  des fichiers `proofs/*.lean` sont alignés (ils disaient MIT). Reste une phrase à corriger à la prochaine révision de
  l'article LeanFlow : `papers/leanflow-engine/leanflow_engine.tex` l. 494 dit encore « MIT License ».
- **Nom du dépôt HF** : « mechanized-t-duality » reprend l'ancien titre. Le renommer casserait les liens existants, ce que
  je ne recommande pas.
