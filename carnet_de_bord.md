# Carnet de bord : PFA 2026-2027

Auteure : Sirine Jelled (4GA, ESAT). Encadrante : Mme Naima Jbeli.

| Date | Ce que j'ai fait | Résultat / Fichier | Prochaine action / Blocage |
| :--- | :--- | :--- | :--- |
| 26/12/2026 | Lancé le solveur volumes finis (Lax-Friedrichs/Rusanov) sur Colab | Erreur L2 relative 0,080 (N = 50) et 0,040 (N = 200) ; `burgers_lax_friedrichs.py` | Comparer avec le PINN |
| 26/12/2026 | Lancé un PINN de base (ν = 0,01, Adam, 2500 époques, CPU) | Erreur L2 relative 0,122, choc étalé | Comprendre l'effet de la viscosité |
| 26/12/2026 | Calcul de contrôle visqueux (`controle_burgers_visqueux.py`) | Erreur d'une solution visqueuse parfaite : 0,125 (ν = 0,01), 0,089 (ν = 0,005), 0,035 (ν = 0,001) | Utiliser ces valeurs comme cibles |
| 26/12/2026 | Envoi de la note de synthèse initiale à Mme Jbeli | PDF de 4 pages | Attendre son retour, puis envoyer un suivi avec résultats |
| 26/12/2026 | Création du compte GitHub, dépôt `pfa-pinns-burgers-euler` et mise à jour du `README.md` | `README.md` validé | Ajouter le PDF et les scripts, lancer `burgers_pinn_nu.py` |
| 27/12/2026 | Essai A : `burgers_pinn_nu.py`, ν = 0,01 / 0,005 / 0,001, points au hasard, 1500 époques, graine 42, CPU | PINN vs réf. visqueuse : 0,021 / 0,018 / 0,128 ; cibles 0,125 / 0,089 / 0,035 ; environ 70 s par ν. Image : `essai_A_3valeurs_1500ep_graine42.png` | Tester ν = 0,001 avec plus d'époques et plusieurs graines |
| 27/12/2026 | Essai B : ν = 0,001, points regroupés (moitié près du choc), 1500 époques, graine 42, CPU | PINN vs exacte 0,191 ; vs réf. visqueuse 0,180 (essai A : 0,142 et 0,128), pas d'amélioration avec une graine. Image : `essai_B_nu0001_regroupe_1500ep_graine42.png` | Essai C (4000 époques), puis graines 0, 1, 2 |
| 27/12/2026 | Essai C : ν = 0,001, points au hasard, 4000 époques, graine 42, CPU | PINN vs exacte 0,034 (cible 0,035) ; vs réf. visqueuse 0,012 ; temps 184,7 s. À 1500 époques (essai A) : 0,142 et 0,128. Image : `essai_C_nu0001_hasard_4000ep_graine42.png` | Graines 0 et 1 à 4000 époques ; puis ν = 0,0005 |
| 28/12/2026 | Essai D : ν = 0,001, points au hasard, 4000 époques, graine 0, CPU | PINN vs exacte 0,032 (cible 0,035) ; vs réf. visqueuse 0,008 ; temps 126,3 s. Image : `essai_D_nu0001_hasard_4000ep_graine0.png` | Graine 1 |
| 28/12/2026 | Essai E : ν = 0,001, points au hasard, 4000 époques, graine 1, CPU | PINN vs exacte 0,044 (cible 0,035) ; vs réf. visqueuse 0,025 ; temps 130,5 s. Même conclusion que les graines 42 et 0, un peu moins précis. Image : `essai_E_nu0001_hasard_4000ep_graine1.png` | Envoyer le suivi à Mme Jbeli ; tester les 1500 époques avec les graines 0 et 1 ; puis ν = 0,0005 |
| 28/12/2026 | Validation des 4 métriques unifiées sur Colab (ν = 0,001, 4000 époques, graine 1) + création de `journal_des_echecs.md` | L2_exacte = 0,043 ; L2_ref = 0,024 ; larg_10_90 = 0,010 ; dep = 0,013 ; TV = 1,026 ; écart intégrale = 0,0046 (à t_final). Valeurs légèrement différentes de l'essai E (0,044 et 0,025) : nouveau lancement/calcul, variation au 3e chiffre. | Prochains essais (ex. ν = 0,0005, ≥ 5 graines) avec métriques automatiques et suivi temporel de l'intégrale |
| 29/12/2026 | Étude de convergence Burgers : Rusanov et Godunov, N = 100 à 1600, cas lisse et cas choc (`solvers/burgers_godunov_convergence.py`) | Cas lisse : ordre 1,00 (L1 et L2) pour les deux schémas. Choc : ordre 1,00 en L1 et 0,50 en L2. Godunov plus précis que Rusanov (choc, N = 100, L1 : 7,05·10⁻³ contre 1,26·10⁻²). Rusanov à N = 200 en L2 : 0,040, cohérent avec l'essai du 26/12. Figure : `benchmarks/burgers_godunov_convergence.png` | Solveur exact de Riemann et HLL pour Sod ; limiteur de pente (ordre 2) | 
| 29/12/2026 | Tube de Sod Euler 1D : exacte (Toro), HLL et HLLC (`solvers/euler_sod_exact_hll_hllc.py`) | p* = 0,30313 et u* = 0,92745 validés ; masse conservée (~0 à 1,1e-16) ; gain largeur contact HLLC/HLL 1,1–1,2× (N=100 : 0,0999 vs 0,1192 ; N=1600 : 0,0233 vs 0,0266) ; contact stationnaire (N=200) : 0 case pour HLLC vs 38 pour HLL. Figure : `benchmarks/sod_hll_hllc.png` | Limiteur de pente (ordre 2) et suivi temporel de l'intégrale |
| 29/12/2026 | PINN Burgers ν = 0,001, 1500 époques, graine 0 (hasard) | PINN vs exacte : 0,147 (cible 0,035) ; vs ref. visq. : 0,133 ; 70,0 s | Passer à ν = 0,0005 (Priorité 7) |
| 29/12/2026 | PINN Burgers ν = 0,001, 1500 époques, graine 1 (hasard) | PINN vs exacte : 0,149 (cible 0,035) ; vs ref. visq. : 0,135 ; 68,2 s | Passer à ν = 0,0005 (Priorité 7) |
| 29/12/2026 | PINN Burgers ν = 0,0005, 4000 époques, graine 0 (hasard) | PINN vs exacte : 0,122 (cible 0,014) ; vs ref. visq. : 0,114 ; 182,2 s. Écart marqué à faible viscosité (bloc métriques figé à vérifier) | Tester graine 1 ou regroupement / suivi intégrale |
| 29/12/2026 | PINN Burgers ν = 0,0005, 4000 époques, graine 1 (hasard) | PINN vs exacte : 0,086 (cible 0,014) ; vs ref. visq. : 0,077 ; 181,8 s. Meilleure que graine 0 (0,122), variance notable à faible viscosité | Tester regroupement des points (Mao) ou corriger bloc métriques figé | 
| 29/12/2026 | PINN Burgers ν = 0,0005, 4000 époques, graine 0 (regroupé) | PINN vs exacte : 0,114 (cible 0,014) ; vs ref. visq. : 0,108 ; 179,9 s. Gain léger vs hasard graine 0 (0,122), reste au-dessus de graine 1 (0,086) | Noter dans journal_des_echecs.md ou clôturer la session |
| 29/12/2026 | PINN Burgers ν = 0,0005, 4000 époques, graine 1 (regroupé) | PINN vs exacte : 0,087 (cible 0,014) ; vs ref. visq. : 0,079 ; 209,7 s. Quasi identique à graine 1 hasard (0,086), pas de gain net sur la variance | Documenter dans journal_des_echecs.md (Priorité 7 bouclée) |
### Run Burgers 1D — nu=0.0005 | 4000 epochs | seed=1 | regroupe
- Temps : 238.2 s
- PINN vs exacte : 0.0874 (cible visqueuse : 0.0137)
- PINN vs ref (L2_ref) : 0.0789
- Largeur choc 10-90 : 0.050 (PINN) vs 0.005 (Ref)
- Oscillations : dep = 0.0097 | TV = 1.0425 (Ref : 1.000)
- Écart intégrale (t_final) : 0.0004
- Note affichage : `pinn_vs_ref` affiché à `0.0` dans le JSON (bug d'appel), valeur réelle `L2_ref = 0.0789`
- Trace brute : `run_nu0.0005_ep4000_seed1_regroupe.json`
### Définitions des métriques unifiées
- `larg_10_90` : largeur effective du choc (distance entre 10 % et 90 % du saut).
- `dep` : dépassement de crête / overshoot (oscillation type Gibbs).
- `TV` : variation totale de la solution (mesure des oscillations).
- `écart_intégrale` : écart de ∫u dx par rapport à la référence (ici à l'instant final ; à étendre à plusieurs instants).
### Campagne multi-graines Burgers 1D ($\nu = 0,0005$), 5 graines, SEEDS = [0,1,2,3,4]
- **Run A (Adam seul, 4000 époques) :** médiane `L2_exacte = 0.1060` (IQR `0.0590`), `L2_ref = 0.0961`, `ecart_integrale = 0.0084` (~`173.4 s`).
- **Run B (Adam + L-BFGS, 4000 époques) :** médiane `L2_exacte = 0.0425` (IQR `0.0253`), `L2_ref = 0.0273`, `ecart_integrale = 0.0016` (~`199.0 s` sur les 5 lignes `lbfgs=True`).
- **Conclusion :** L-BFGS réduit l'erreur `L2_exacte` de **-59.9 %**, `L2_ref` de **-71.6 %** et `ecart_integrale` de **-80.9 %** (la graine 3 reste le point à surveiller : `L2_exacte = 0.1035`).
- **Fichiers associés :** `benchmarks/multigraines_runA_adam_only.png`, `benchmarks/multigraines_runB_lbfgs.png`, `benchmarks/comparaison_runA_runB.xlsx`.
### Validation Phase 1 — Burgers 1D (O1 vs O2 MUSCL minmod, N = 100..1600)
- **Ordre 1 (Rusanov & Godunov) :** ordre L1 ≈ `1.00` (lisse & choc), L2 ≈ `0.50` sur choc.
- **Conservation (`derive_int`) :** `2.22e-16` en périodique (cas lisse). Sur le choc non périodique, `derive_int = 6.67e-01` s'explique exactement par le flux entrant à `x = 0` (`(0.5 - 0.3)/0.3 = 0.667`).
- **Ordre 2 (minmod + Euler explicite) :** choc plus net (`L1 = 3.24e-03` vs `7.05e-03` à `N=100`), mais dégradation en lisse (plateaux dus à l'intégration temporelle O1 sans RK2-TVD).
- **Figure :** `benchmarks/burgers_convergence_ordre1_ordre2.png`.
### Validation Phase 1 — Euler 1D / Tube de Sod (Toro exact + HLL / HLLC)
- **Référence exacte (Toro) :** `p* = 0.30313`, `u* = 0.92745` (conformes aux valeurs de référence).
- **Conservation temporelle (`ρ, ρu, E`) :** bilan de flux exact à la précision machine (`~1e-16` sur `ρ`, `ρu` et `E` pour HLL et HLLC à `N = 400`).
- **Remarque physique :** la variation brute de quantité de mouvement (`0.18`) correspond exactement à l'impulsion de pression aux bords `(pL - pR) * t_final = (1.0 - 0.1) * 0.2 = 0.18`.
- **Statut Phase 1 (V&V numérique) :** **100 % validée et clôturée.**
- **Fichiers :** `solvers/euler_sod_exact_hll_hllc.py`, `benchmarks/sod_hll_hllc.png`.
- **Sod MUSCL + RK2 :** comparaison HLL O1, HLLC O1 et HLLC O2 (`minmod` + RK2) dans `solvers/euler_sod_phase1.py` ; ordre L1 hors zones à `1.00` de `N=200` à `1600`, conservation à la précision machine, preuve dans `benchmarks/tableau_sod_hors_choc.md`.
- **Référence Cole-Hopf :** validation de la référence visqueuse fine (`N = 2048`, `nu = 0.01`, `t = 0.2`) contre Cole-Hopf (`L1 = 1.502e-03`, `L2 = 2.133e-03`), preuve dans `benchmarks/validation_cole_hopf_ref.png`.
