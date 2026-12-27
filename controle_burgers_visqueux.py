# Calcul de controle : quelle erreur a une solution VISQUEUSE PARFAITE
# par rapport a la solution exacte NON visqueuse ?
#
# Equation : u_t + (u*u/2)_x = nu * u_xx
# Depart   : u = 1 pour x < 0,3 et u = 0 ensuite
# Bords    : u = 1 a gauche, u = 0 a droite (comme dans le code du PINN)
# On calcule la solution avec beaucoup de cases (solveur tres fin), puis on la
# compare a la solution exacte non visqueuse sur 200 points, comme pour le PINN.

import numpy as np


def burgers_visqueux(nu, N, t_final=0.4, cfl=0.8):
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    u = np.where(x < 0.3, 1.0, 0.0)
    t = 0.0
    while t < t_final:
        # pas de temps : regle CFL ET limite due a la viscosite
        dt = min(cfl * dx / max(np.max(np.abs(u)), 1e-12), 0.4 * dx * dx / nu)
        if t + dt > t_final:
            dt = t_final - t
        ue = np.concatenate(([1.0], u, [0.0]))      # cases fantomes aux bords
        uG, uD = ue[:-1], ue[1:]
        a = np.maximum(np.abs(uG), np.abs(uD))
        # flux : moyenne + securite (Rusanov) - terme de viscosite
        F = 0.25 * (uG**2 + uD**2) - 0.5 * a * (uD - uG) - nu * (uD - uG) / dx
        u = u - dt / dx * (F[1:] - F[:-1])
        t += dt
    return x, u


def largeur_10_90(x, u):
    # distance entre u = 0,9 et u = 0,1 : mesure "a quel point le choc est etale"
    i1 = np.argmax(u < 0.9)
    i2 = np.argmax(u < 0.1)
    return x[i2] - x[i1]


# 200 points de comparaison (les memes cases que le solveur volumes finis)
xc = (np.arange(200) + 0.5) / 200
u_exacte = np.where(xc < 0.3 + 0.5 * 0.4, 1.0, 0.0)   # choc en x = 0,5

for nu, N in [(0.01, 1000), (0.005, 1000), (0.001, 2000)]:
    x, u = burgers_visqueux(nu, N)
    u200 = np.interp(xc, x, u)
    erreur = np.linalg.norm(u200 - u_exacte) / np.linalg.norm(u_exacte)
    print(f"nu = {nu:5.3f} : erreur L2 relative = {erreur:.3f} | "
          f"largeur du choc (10%-90%) = {largeur_10_90(x, u):.3f}")
