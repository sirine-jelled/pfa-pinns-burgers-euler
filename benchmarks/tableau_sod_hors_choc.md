# Erreur L1 relative sur `ρ` hors zones de choc et de contact (Tube de Sod, `t = 0.2`)

- **Positions exactes des discontinuités :** contact en `x = 0.6855`, choc en `x = 0.8504`.
- **Fenêtre exclue :** `|x - x_contact| <= 0.10` et `|x - x_choc| <= 0.05`.
- **Figure associée :** `benchmarks/sod_phase1_complet.png`.

| Schéma | N | Erreur L1 globale | Ordre global | Erreur L1 hors zones | Ordre hors zones |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **HLL O1** | 100 | `2.98e-02` | — | `2.00e-02` | — |
| **HLL O1** | 200 | `1.89e-02` | `0.65` | `1.23e-02` | `0.70` |
| **HLL O1** | 400 | `1.20e-02` | `0.66` | `7.40e-03` | `0.73` |
| **HLL O1** | 800 | `7.59e-03` | `0.66` | `4.37e-03` | `0.76` |
| **HLL O1** | 1600 | `4.78e-03` | `0.67` | `2.54e-03` | `0.78` |
| **HLLC O1** | 100 | `2.75e-02` | — | `1.93e-02` | — |
| **HLLC O1** | 200 | `1.75e-02` | `0.65` | `1.19e-02` | `0.69` |
| **HLLC O1** | 400 | `1.11e-02` | `0.65` | `7.23e-03` | `0.72` |
| **HLLC O1** | 800 | `7.04e-03` | `0.66` | `4.28e-03` | `0.75` |
| **HLLC O1** | 1600 | `4.42e-03` | `0.67` | `2.49e-03` | `0.78` |
| **HLLC O2 (MUSCL + RK2)** | 100 | `1.37e-02` | — | `7.45e-03` | — |
| **HLLC O2 (MUSCL + RK2)** | 200 | `7.50e-03` | `0.87` | `3.74e-03` | `0.99` |
| **HLLC O2 (MUSCL + RK2)** | 400 | `4.24e-03` | `0.82` | `1.87e-03` | `1.00` |
| **HLLC O2 (MUSCL + RK2)** | 800 | `2.43e-03` | `0.80` | `9.33e-04` | `1.00` |
| **HLLC O2 (MUSCL + RK2)** | 1600 | `1.36e-03` | `0.84` | `4.65e-04` | `1.00` |

## Lecture rapide (pour l'oral)
- Exclure les discontinuités réduit nettement l'erreur L1 (`2.54e-03` vs `4.78e-03` pour HLL O1 à `N = 1600`) et révèle un ordre de convergence **1.00** stable pour **HLLC O2 (MUSCL minmod + RK2)**.
- L'ordre hors zones de HLLC O2 reste **1.00** (et non 2.00) car le limiteur `minmod` redescend à l'ordre 1 aux coins de la détente qui restent dans le domaine évalué.
## Erreur L2 relative sur les variables conservées (`HLLC ordre 2`, Tube de Sod)

| Zone | N | `rho` (ordre) | `rho*u` (ordre) | `E` (ordre) |
| :--- | :---: | :---: | :---: | :---: |
| **Globale** | 100 | `2.46e-02` (—) | `7.26e-02` (—) | `2.45e-02` (—) |
| **Globale** | 200 | `1.72e-02` (`0.52`) | `5.18e-02` (`0.49`) | `1.66e-02` (`0.56`) |
| **Globale** | 400 | `1.31e-02` (`0.39`) | `3.90e-02` (`0.41`) | `1.17e-02` (`0.51`) |
| **Globale** | 800 | `1.02e-02` (`0.35`) | `3.04e-02` (`0.36`) | `8.73e-03` (`0.42`) |
| **Globale** | 1600 | `7.48e-03` (`0.45`) | `2.10e-02` (`0.54`) | `5.02e-03` (`0.80`) |
| **Hors zones** | 100 | `1.19e-02` (—) | `3.61e-02` (—) | `1.47e-02` (—) |
| **Hors zones** | 200 | `6.65e-03` (`0.84`) | `2.13e-02` (`0.76`) | `8.42e-03` (`0.80`) |
| **Hors zones** | 400 | `3.70e-03` (`0.85`) | `1.22e-02` (`0.80`) | `4.78e-03` (`0.82`) |
| **Hors zones** | 800 | `2.03e-03` (`0.86`) | `6.93e-03` (`0.82`) | `2.67e-03` (`0.84`) |
| **Hors zones** | 1600 | `1.11e-03` (`0.87`) | `3.87e-03` (`0.84`) | `1.48e-03` (`0.85`) |
