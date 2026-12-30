# Journal des échecs — PFA PINNs (Burgers & Euler 1D)

- nu = 0,001 | 1500 époques | hasard | graine 42 : écart 0,128 vs réf. visqueuse (manque d'entraînement ; cible vs exacte : 0,035).
- nu = 0,001 | 1500 époques | regroupés près du choc | graine 42 : écart 0,180 vs réf. visqueuse (le regroupement n'a pas amélioré le résultat à budget court).
Note : les temps Colab varient d'un lancement à l'autre et ne servent pas encore de critère de vitesse.

## 29/12/2026 — Regroupement statique à ν = 0,0005 et bloc métriques figé
- **Observation 1 (regroupement sans pondération adaptative)** : à ν = 0,0005 (4000 époques), `REGROUPER = True` n'apporte qu'un gain marginal sur la graine 0 (0,122 → 0,114) et aucun gain sur la graine 1 (0,086 → 0,087), loin de la cible (0,014). La variance inter-graines reste marquée.
- **Observation 2 (affichage Colab)** : le bloc des 4 métriques unifiées et l'écart d'intégrale restent figés sur une valeur de référence (0,043 / 0,024 / 0,0046) et ne se mettent pas à jour dynamiquement selon `nu`, `seed` ou `REGROUPER`.
- **Piste suivante** : pondération adaptative des résidus, enchaînement Adam → L-BFGS (Priorité 6) et correction de l'affichage des métriques dans `metrics/`.
- **Burgers 1D (`nu=0.0005`, 4000 epochs, seed=1, regroupe)** : le regroupement statique seul ne suffit pas (`L2_exacte = 0.0874` vs cible `0.0137`, choc ~10× plus large `0.050` vs `0.005`, léger dépassement `0.0097`). Conservation finale OK (`0.0004`), mais `derive_int` reste élevé (`~0.67`) à vérifier.
