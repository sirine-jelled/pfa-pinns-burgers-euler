# Carnet de bord : PFA 2026-2027

Auteure : Sirine Jelled (4GA, ESAT). Encadrante : Mme Naima Jbeli.

| Date | Ce que j'ai fait | Résultat / Fichier | Prochaine action / Blocage |
| :--- | :--- | :--- | :--- |
| 26/12/2026 | Lancé le solveur volumes finis (Lax-Friedrichs/Rusanov) sur Colab | Erreur L2 relative 0,080 (N = 50) et 0,040 (N = 200) ; `burgers_lax_friedrichs.py` | Comparer avec le PINN |
| 26/12/2026 | Lancé un PINN de base (ν = 0,01, Adam, 2500 époques, CPU) | Erreur L2 relative 0,122, choc étalé | Comprendre l'effet de la viscosité |
| 26/12/2026 | Calcul de contrôle visqueux (`controle_burgers_visqueux.py`) | Erreur d'une solution visqueuse parfaite : 0,125 (ν = 0,01), 0,089 (ν = 0,005), 0,035 (ν = 0,001) | Utiliser ces valeurs comme cibles |
| 26/12/2026 | Envoi de la note de synthèse initiale à Mme Jbeli | PDF de 4 pages | Attendre son retour, puis envoyer un suivi avec résultats |
| 26/12/2026 | Création du compte GitHub, dépôt `pfa-pinns-burgers-euler` et mise à jour du `README.md` | `README.md` validé | Ajouter le PDF et les scripts, lancer `burgers_pinn_nu.py` |
