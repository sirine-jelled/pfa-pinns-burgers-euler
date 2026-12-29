# Application des PINNs aux équations de Burgers et d'Euler 1D

**PFA 2026–2027** — Sirine Jelled (4GA Génie Aéronautique, ESAT)  
**Encadrante** : Mme Naima Jbeli

## Objectif
Étudier jusqu'où un réseau de neurones informé par la physique (PINN) peut capturer un choc sur Burgers 1D puis Euler 1D (tube de Sod), en comparant à un solveur de volumes finis validé.

## Structure du dépôt
- `solvers/` : solveurs volumes finis (`burgers_lax_friedrichs.py`, `controle_burgers_visqueux.py`)
- `pinn/` : scripts PINN Burgers (`burgers_pinn_premier_essai.py`, `burgers_pinn_nu.py`)
- `benchmarks/` : figures comparatives des essais (`essai_*.png`)
- `docs/` : note de synthèse initiale (`Note_de_synthese_PFA_2026_2027.pdf`)
- `carnet_de_bord.md`, `journal_des_echecs.md`, `README.md` : suivi et retours d'expérience
- `metrics/` : module des 4 métriques unifiées (`calcul_metriques.py`)
