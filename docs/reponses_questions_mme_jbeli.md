# Réponses aux questions clés du PFA 

**Projet :** Application des réseaux de neurones informés par la physique (PINNs) aux équations de Burgers et d'Euler 1D : vers la modélisation des écoulements hypersoniques.

## Bloc 1 — Fondements mathématiques et physiques

### 1. Formulation conservative vs non conservative

En présence de chocs, la forme non conservative peut donner une mauvaise vitesse de choc car elle ne respecte pas les sauts de Rankine-Hugoniot. Pour y remédier :

* Sur **Burgers**, la résiduelle est écrite sous **forme conservative** : $\partial_t u + \partial_x\left(\frac{u^2}{2}\right) = 0$ (au lieu de $u\,\partial_x u$).

* Sur **Euler 1D**, le PINN prédit directement les **variables conservatives** $(\rho, \rho u, E)$ avec le résidu $\partial_t \mathbf{U} + \partial_x \mathbf{F}(\mathbf{U}) = 0$.

* En complément, pour vérifier la conservation globale, une **perte intégrale (forme faible)** ou un suivi temporel de $\int \mathbf{U}\,dx$ sur plusieurs instants est intégré (notamment dans le script de campagne multi-graines).

### 2. Condition d'entropie et non-unicité

Pour Burgers non visqueux, la forme faible seule admet plusieurs solutions mathématiques (notamment un choc de détente non physique). Pour ne garder que la **solution physiquement admissible (entropique)**, trois critères sont utilisés :

1. **La limite visqueuse :** entraîner d'abord le PINN avec une petite viscosité ($\nu > 0$, comme $\nu = 0{,}001$ puis $0{,}0005$) et faire tendre $\nu \to 0^+$. La viscosité élimine naturellement les solutions non entropiques.

2. **La condition de Lax** au niveau du choc : la vitesse du choc $s$ doit vérifier $u_L > s > u_R$ (les caractéristiques entrent dans le choc).

3. **La validation V&V :** comparer le profil obtenu avec le solveur de référence (Godunov / solution exacte entropique).

### 3. Transition vers l'hypersonique ($M \ge 5$)

Passer du tube de Sod à un écoulement hypersonique ($M \ge 5$) introduit quatre verrouillages majeurs :

1. **Chocs très raides et très fins :** forts gradients de densité, pression et température, ce qui rend l'apprentissage par un PINN standard très difficile (lissage excessif ou oscillations de Gibbs).

2. **Couplage fort énergie / pression :** l'énergie cinétique domine fortement, ce qui provoque des problèmes d'échelle dans la fonction de perte (loss) et exige un bon adimensionnement.

3. **Raideur numérique (stiffness) :** la dynamique est beaucoup plus déséquilibrée entre les zones lisses et les zones de choc, ce qui ralentit la convergence et augmente la variance inter-graines.

4. **Limite du modèle physique :** à $M \ge 5$, l'hypothèse du gaz parfait calorifiquement parfait devient invalide (effets de gaz réel : vibration moléculaire, dissociation, voire ionisation et rayonnement).

## Bloc 2 — Solveur de référence (V&V)

### 4. Choix des flux numériques (HLL vs HLLC)

**HLLC est préférable à HLL** dès qu'on veut analyser finement la structure du tube de Sod, car HLL (à 2 ondes) lisse trop fortement la discontinuité de contact. On garde HLL uniquement comme **baseline simple et robuste** (pour comparer le niveau de diffusion numérique), tandis que **HLLC** (qui restaure l'onde de contact) et surtout le **solveur exact de Riemann** servent de référence principale pour mesurer la largeur d'interface et la comparer au PINN sans biais de lissage.

### 5. Critères de convergence

* **Ordre de convergence :** un schéma d'ordre 1 (ex. Godunov / Lax-Friedrichs sans limiteur) a un ordre empirique proche de **1** (souvent un peu plus faible près des chocs/discontinuités de contact). Avec un **limiteur de pente** (type MUSCL/TVD), on vise l'ordre **2** dans les zones régulières, avec une dégradation locale vers l'ordre 1 aux extremums/chocs (vérifié par régression $\log(\text{erreur})$ vs $\log(N)$ pour $N \in \{100, 200, 400, 800, 1600\}$).

* **Validation de la solution exacte de Riemann :** vérification (1) des relations de saut de Rankine-Hugoniot sur les chocs, (2) de l'invariance d'échelle et de la cohérence des états intermédiaires (raréfaction, contact, choc), (3) de la convergence du solveur numérique vers cette solution quand $N$ augmente, et (4) de la conservation globale des invariants.

### 6. Cohérence des unités et adimensionnement

Oui, l'adimensionnement est indispensable avant l'entraînement du PINN (normalisation par des échelles de référence $\rho_0, L, u_0, p_0$ ou $a_0$), afin d'éviter qu'un terme (souvent la pression ou l'énergie totale) n'écrase les autres dans la fonction de perte et ne déséquilibre les gradients. Sur le tube de Sod, les ordres de grandeur restent modérés, mais la normalisation reste une bonne pratique ; pour le régime hypersonique ($M \ge 5$), l'adimensionnement et la normalisation des résidus deviennent critiques.

## Bloc 3 — PINNs, optimisation et reproductibilité

### 7. Enchaînement Adam → L-BFGS

Adam est d'abord utilisé pour une exploration globale robuste. Le basculement vers **L-BFGS** (sur un jeu de points de collocation **figés**) est déclenché par un critère objectif combiné : soit un **nombre d'époques minimal atteint** (ex. 4 000 époques), soit un **plateau de la loss** (variation relative faible sur les dernières centaines d'époques). Pendant L-BFGS, on surveille également la **stabilité du line search (strong Wolfe)** et l'indice d'oscillation (**TV** / dépassement de crête) afin d'arrêter ou rejeter le raffinement si L-BFGS amplifie des oscillations de Gibbs.

### 8. Multi-graines et protocole statistique

Pour garantir la reproductibilité malgré la forte variance des PINNs près des chocs, chaque configuration est exécutée sur **au moins** $n = 5$ **graines aléatoires fixes** (ex. `SEEDS = [0, 1, 2, 3, 4]`). Comme la distribution des erreurs comporte parfois des cas d'échec ou des valeurs aberrantes, les résultats sont synthétisés par des statistiques robustes : **médiane**, **quartiles (**$Q_1, Q_3$**)**, **écart interquartile (**$\text{IQR} = Q_3 - Q_1$**)** ainsi que le **min/max** pour rendre visibles les échecs sans qu'ils soient masqués par une moyenne.

### 9. Contraintes Google Colab

Sur l'environnement gratuit **Google Colab (GPU T4 / RAM standard)**, un run Burgers 1D à 4 000 époques prend environ **3 à 4 minutes** (ex. \~238 s observées pour `nu = 0.0005`). Une campagne de 5 graines dure donc **15 à 20 minutes**. Pour éviter les déconnexions et les expériences tronquées : chaque graine est sauvegardée au fil de l'eau dans un fichier **CSV/JSON** (avec `flush`), et les ablations lourdes (multi-architectures ou Euler 1D) sont découpées en **lots courts** d'une seule configuration modifiée à la fois.

## Bloc 4 — Protocole d'ablation et métriques

### 10. Séparation des effets (ablation)

Pour isoler rigoureusement chaque facteur, une **ablation « un facteur à la fois » (OFAT — One-Factor-At-a-Time)** est appliquée à partir d'une **baseline figée** (ex. MLP standard, $\nu$ fixé, mêmes `SEEDS = [0, 1, 2, 3, 4]`, même budget d'entraînement) :

1. **Effet de l'architecture seul :** comparaison MLP vs Modified MLP / Fourier features *sans* modifier la régularisation (ni RAR, ni pondération adaptative, ni $\nu_{\text{art}}$).

2. **Effet de la régularisation seul :** l'architecture de base reste fixe et un seul mécanisme est activé à la fois (soit pondération adaptative, soit échantillonnage RAR, soit $\nu_{\text{art}}$).

3. **Combinaison finale :** seuls les éléments ayant prouvé un gain mesurable sur la médiane/IQR sont combinés.

### 11. Métriques de conservation

Un résidu ponctuel faible ne garantissant pas la conservation globale près d'un choc, l'erreur de conservation est mesurée **intégralement sur tout le domaine et au cours du temps** :

* Sur **Burgers 1D** (intégré dans la campagne multi-graines), on calcule $\int_0^1 u(x, t)\,dx$ sur plusieurs instants ($t \in \{0{,}1,\; 0{,}2,\; 0{,}3,\; 0{,}4\}$) et on la compare à la valeur théorique $0{,}3 + 0{,}5\,t$ (`ecart_integrale` = pire écart sur ces instants).

* Sur **Euler 1D (tube de Sod)**, ce même suivi temporel sera étendu aux trois grandeurs conservées : masse ($\int \rho\,dx$), quantité de mouvement ($\int \rho u\,dx$) et énergie totale ($\int E\,dx$).

* *Transparence sur l'état actuel :* sur le run pilote déjà archivé (`nu = 0.0005`, `seed = 1`, regroupé), seul l'écart final ($t_{\text{final}}$) était validé (`0.0004`), et le suivi temporel complet (`derive_int`) est justement ajouté dans la campagne multi-graines.