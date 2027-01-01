# Notations, adimensionnement et métriques (Phase 1 — V&V)

Ce document fige les conventions mathématiques, l'adimensionnement des équations, la grille d'évaluation et la normalisation utilisée pour les solveurs de référence (Burgers 1D, Euler 1D) et les PINNs.

---

## 1. Équation de Burgers 1D (déjà sans dimension)
- **Forme conservative :** $\partial_t u + \partial_x \left(\frac{u^2}{2}\right) = \nu\,\partial_{xx} u$
- **Domaine :** $x \in [0, 1]$, temps final $t = 0{,}3$ (cas lisse périodique) et $t = 0{,}4$ (cas choc non périodique).
- **Paramètre :** viscosité cinématique adimensionnelle $\nu \in \{0{,}01,\ 0{,}005,\ 0{,}001,\ 0{,}0005\}$.
- **Conservation attendue :**
  - Cas lisse périodique : $\int_0^1 u(x,t)\,dx$ constante (dérive numérique $\approx 2{,}22\times 10^{-16}$).
  - Cas choc non périodique ($u_G=1$, $u_D=0$ à $x=0{,}3$) : $\int_0^1 u(x,t)\,dx = 0{,}3 + 0{,}5\,t$ (soit $0{,}5$ à $t=0{,}4$ ; la variation relative de $0{,}667$ vient du flux entrant en $x=0$).

---

## 2. Système d'Euler 1D — Tube de Sod (unités normalisées)
- **Variables primitives :** $W = (\rho, u, p)$ (densité, vitesse, pression).
- **Variables conservées :** $U = (\rho,\ \rho u,\ E)$ avec $E = \frac{p}{\gamma - 1} + \frac{1}{2}\rho u^2$ et $\gamma = 1{,}4$.
- **Équation conservative :** $\partial_t U + \partial_x F(U) = 0$, avec $F(U) = \big(\rho u,\ \rho u^2 + p,\ u(E+p)\big)$.
- **Adimensionnement :** les grandeurs de référence sont celles de l'état gauche ($\rho_0 = 1$, $p_0 = 1$, $L_0 = 1$, vitesse de référence $u_0 = \sqrt{p_0/\rho_0} = 1$, temps $t_0 = L_0 / u_0 = 1$).
- **Conditions initiales (diaphragme en $x_0 = 0{,}5$, domaine $[0, 1]$, $t_{\text{final}} = 0{,}2$) :**
  - Gauche ($x < 0{,}5$) : $(\rho, u, p) = (1{,}0,\ 0{,}0,\ 1{,}0)$
  - Droite ($x \ge 0{,}5$) : $(\rho, u, p) = (0{,}125,\ 0{,}0,\ 0{,}1)$
- **Solution exacte (Toro) :** $p^* = 0{,}30313$, $u^* = 0{,}92745$ ; positions à $t = 0{,}2$ : contact en $x_c = 0{,}6855$, choc en $x_s = 0{,}8504$.
- **Conservation attendue :** $\int_0^1 U(x,t)\,dx = \int_0^1 U(x,0)\,dx + \big(0,\ p_G - p_D,\ 0\big)\,t$. Pour $t = 0{,}2$, la quantité de mouvement augmente exactement de $(1{,}0 - 0{,}1)\times 0{,}2 = 0{,}18$.

---

## 3. Normalisation des variables pour le PINN Euler 1D
Afin d'éviter qu'une variable ou un résidu ne domine la fonction de perte lors de l'entraînement du PINN :
- **Entrées $(x, t)$ :** ramenées dans $[-1, 1]$ par transformation affine à partir de $[0, 1] \times [0, t_{\text{final}}]$.
- **Sorties $(\rho, u, p)$ :** déjà adimensionnées en $[0, 1] \times [0, 1] \times [0{,}1, 1]$. Pour garantir la positivité physique de la densité et de la pression ($\rho > 0$, $p > 0$), on peut appliquer une sortie positive (ex. `softplus` ou exponentielle bornée) puis calculer $U = (\rho, \rho u, E)$.
- **Résidus normalisés :** chaque résidu de l'équation conservative $\mathcal{R}_k = \partial_t U_k + \partial_x F_k(U)$ est divisé par un facteur d'échelle caractéristique $s_k$ (ordre de grandeur de $\max |U_k| / t_{\text{final}}$ ou norme initiale) afin d'équilibrer masse, quantité de mouvement et énergie dans la loss totale.

---

## 4. Grille d'évaluation et métriques unifiées
- **Maillages V&V (volumes finis) :** $N \in \{100, 200, 400, 800, 1600\}$.
- **Grille d'évaluation PINN (Burgers) :** toujours préciser le nombre de points (ex. cible visqueuse $\nu = 0{,}0005$ : $L_2 = 0{,}0137$ à $200$ points contre $0{,}028$ à $1000$ points).
- **Métriques :**
  - `err_L1` relative (globale et **hors zones de choc/contact** : $|x - x_c| > 0{,}10$ et $|x - x_s| > 0{,}05$ pour Sod).
  - `L2_exacte` et `L2_ref` : erreur quadratique relative par rapport à la solution exacte / de référence.
  - `larg_10_90` : largeur du choc ou du contact entre $10\,\%$ et $90\,\%$ du saut.
  - `dec_choc` : décalage signé de la position du choc (négatif = retard).
  - `dep` : dépassement de crête (overshoot type Gibbs).
  - `TV` : variation totale (mesure des oscillations parasites).
  - `derive_int` / `ecart_integrale` : écart absolu maximal au bilan intégral exact au cours du temps.
