# Mini solveur de Burgers (volumes finis) : un choc qui avance
# Equation : u_t + (u*u/2)_x = 0
# Depart : u = 1 a gauche, u = 0 a droite (probleme de Riemann)

import numpy as np
import matplotlib.pyplot as plt


def flux(u):
    # Le flux de Burgers : u*u/2
    return 0.5 * u * u


def solveur(N, t_final, cfl=0.8):
    # 1) Le tube [0,1] est coupe en N cases
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx          # centre de chaque case

    # 2) Valeurs de depart : saut en x = 0,3
    u = np.where(x < 0.3, 1.0, 0.0)

    t = 0.0
    while t < t_final:
        # 3) Pas de temps (regle CFL)
        dt = cfl * dx / max(np.max(np.abs(u)), 1e-12)
        if t + dt > t_final:
            dt = t_final - t

        # 4) Cases fantomes aux bords (on recopie les cases du bord)
        u_ext = np.concatenate(([u[0]], u, [u[-1]]))

        # 5) Valeurs a gauche et a droite de chaque bord entre deux cases
        uG = u_ext[:-1]
        uD = u_ext[1:]

        # 6) Flux a chaque bord : moyenne + terme de securite (lissage)
        a = np.maximum(np.abs(uG), np.abs(uD))
        F = 0.5 * (flux(uG) + flux(uD)) - 0.5 * a * (uD - uG)

        # 7) Nouvelle valeur = ancienne + ce qui entre - ce qui sort
        u = u - dt / dx * (F[1:] - F[:-1])
        t += dt

    return x, u


def solution_exacte(x, t):
    # Le choc avance a la vitesse (1 + 0) / 2 = 0,5
    position_choc = 0.3 + 0.5 * t
    return np.where(x < position_choc, 1.0, 0.0)


t_final = 0.4
plt.figure(figsize=(8, 4))

for N in (50, 200):
    x, u = solveur(N, t_final)
    u_ex = solution_exacte(x, t_final)
    erreur = np.linalg.norm(u - u_ex) / np.linalg.norm(u_ex)
    print(f"N = {N:4d} cases : erreur L2 relative = {erreur:.3f}")
    plt.plot(x, u, "o-", markersize=3, label=f"Calcul, {N} cases")

x_fin = np.linspace(0, 1, 2000)
plt.plot(x_fin, solution_exacte(x_fin, t_final), "k--", label="Solution exacte")
plt.xlabel("x")
plt.ylabel("u")
plt.title(f"Burgers : choc a t = {t_final}")
plt.legend()
plt.grid(True)
plt.savefig("burgers.png", dpi=120)
plt.show()
