# Phase 1 (V&V) : tube de Sod, version COMPLETE
#
#   1.2  erreur HORS des zones de choc et de contact
#   1.3  erreurs sur les VARIABLES CONSERVEES (rho, rho*u, E) - L1 et L2
#   1.4  solveur d'ordre 2 (reconstruction MUSCL avec limiteur minmod + Runge-Kutta 2)
#   +    derive de conservation sur TOUT le temps (pas seulement a la fin)
#
# Schemas compares : HLL ordre 1, HLLC ordre 1, HLLC ordre 2 (MUSCL).
# Maillages : N = 100, 200, 400, 800, 1600.   Etat de Sod : gamma = 1,4, t = 0,2.

import numpy as np
import matplotlib.pyplot as plt

GAMMA = 1.4
X0, T_FINAL = 0.5, 0.2
ETAT_G = (1.0, 0.0, 1.0)         # (rho, u, p)
ETAT_D = (0.125, 0.0, 0.1)
MAILLAGES = [100, 200, 400, 800, 1600]

# Zones exclues pour l'erreur "hors choc" : demi-largeur autour du contact et du choc
DEMI_LARGEUR_CONTACT = 0.10
DEMI_LARGEUR_CHOC = 0.05


# ===================================================== solution exacte (Toro)
def _f_et_df(p, rhoK, pK, cK):
    g = GAMMA
    if p > pK:
        A = 2.0 / ((g + 1.0) * rhoK)
        B = (g - 1.0) / (g + 1.0) * pK
        f = (p - pK) * np.sqrt(A / (p + B))
        df = np.sqrt(A / (B + p)) * (1.0 - (p - pK) / (2.0 * (B + p)))
    else:
        f = 2.0 * cK / (g - 1.0) * ((p / pK) ** ((g - 1.0) / (2.0 * g)) - 1.0)
        df = (1.0 / (rhoK * cK)) * (p / pK) ** (-(g + 1.0) / (2.0 * g))
    return f, df


def etat_etoile():
    rhoL, uL, pL = ETAT_G
    rhoR, uR, pR = ETAT_D
    cL, cR = np.sqrt(GAMMA * pL / rhoL), np.sqrt(GAMMA * pR / rhoR)
    p = 0.5 * (pL + pR)
    for _ in range(100):
        fL, dfL = _f_et_df(p, rhoL, pL, cL)
        fR, dfR = _f_et_df(p, rhoR, pR, cR)
        p_new = max(p - (fL + fR + (uR - uL)) / (dfL + dfR), 1e-8)
        if abs(p_new - p) < 1e-12 * 0.5 * (p_new + p):
            p = p_new
            break
        p = p_new
    fL, _ = _f_et_df(p, rhoL, pL, cL)
    fR, _ = _f_et_df(p, rhoR, pR, cR)
    return p, 0.5 * (uL + uR) + 0.5 * (fR - fL)


def solution_exacte_point(S):
    g = GAMMA
    g1, g2 = (g - 1) / (2 * g), (g + 1) / (2 * g)
    g3, g4, g5 = 2 * g / (g - 1), 2 / (g - 1), 2 / (g + 1)
    g6, g7 = (g - 1) / (g + 1), (g - 1) / 2
    rhoL, uL, pL = ETAT_G
    rhoR, uR, pR = ETAT_D
    cL, cR = np.sqrt(g * pL / rhoL), np.sqrt(g * pR / rhoR)
    ps, us = etat_etoile()
    if S <= us:
        if ps <= pL:
            if S <= uL - cL:
                return rhoL, uL, pL
            c_et = cL * (ps / pL) ** g1
            if S > us - c_et:
                return rhoL * (ps / pL) ** (1 / g), us, ps
            u = g5 * (cL + g7 * uL + S)
            c = g5 * (cL + g7 * (uL - S))
            return rhoL * (c / cL) ** g4, u, pL * (c / cL) ** g3
        Sc = uL - cL * np.sqrt(g2 * ps / pL + g1)
        if S <= Sc:
            return rhoL, uL, pL
        return rhoL * ((ps / pL + g6) / (g6 * ps / pL + 1)), us, ps
    if ps > pR:
        Sc = uR + cR * np.sqrt(g2 * ps / pR + g1)
        if S >= Sc:
            return rhoR, uR, pR
        return rhoR * ((ps / pR + g6) / (g6 * ps / pR + 1)), us, ps
    if S >= uR + cR:
        return rhoR, uR, pR
    c_et = cR * (ps / pR) ** g1
    if S <= us + c_et:
        return rhoR * (ps / pR) ** (1 / g), us, ps
    u = g5 * (-cR + g7 * uR + S)
    c = g5 * (cR - g7 * (uR - S))
    return rhoR * (c / cR) ** g4, u, pR * (c / cR) ** g3


def solution_exacte(x, t=T_FINAL):
    etats = np.array([solution_exacte_point((xi - X0) / t) for xi in x])
    return etats[:, 0], etats[:, 1], etats[:, 2]


def positions_ondes():
    """Positions du contact et du choc a t = T_FINAL."""
    ps, us = etat_etoile()
    rhoR, uR, pR = ETAT_D
    cR = np.sqrt(GAMMA * pR / rhoR)
    g1, g2 = (GAMMA - 1) / (2 * GAMMA), (GAMMA + 1) / (2 * GAMMA)
    vitesse_choc = uR + cR * np.sqrt(g2 * ps / pR + g1)
    return X0 + us * T_FINAL, X0 + vitesse_choc * T_FINAL


# ================================================================ solveurs
def prim_vers_cons(rho, u, p):
    return np.array([rho, rho * u, p / (GAMMA - 1) + 0.5 * rho * u ** 2])


def cons_vers_prim(U):
    rho = U[0]
    u = U[1] / rho
    return rho, u, (GAMMA - 1) * (U[2] - 0.5 * rho * u ** 2)


def flux_euler(U):
    rho, u, p = cons_vers_prim(U)
    return np.array([rho * u, rho * u ** 2 + p, u * (U[2] + p)])


def _vitesses(UG, UD):
    rG, uG, pG = cons_vers_prim(UG)
    rD, uD, pD = cons_vers_prim(UD)
    cG, cD = np.sqrt(GAMMA * pG / rG), np.sqrt(GAMMA * pD / rD)
    return (rG, uG, pG), (rD, uD, pD), np.minimum(uG - cG, uD - cD), np.maximum(uG + cG, uD + cD)


def flux_hll(UG, UD):
    _, _, SG, SD = _vitesses(UG, UD)
    FG, FD = flux_euler(UG), flux_euler(UD)
    F_hll = (SD * FG - SG * FD + SG * SD * (UD - UG)) / (SD - SG)
    return np.where(SG >= 0, FG, np.where(SD <= 0, FD, F_hll))


def flux_hllc(UG, UD):
    (rG, uG, pG), (rD, uD, pD), SG, SD = _vitesses(UG, UD)
    Se = ((pD - pG + rG * uG * (SG - uG) - rD * uD * (SD - uD))
          / (rG * (SG - uG) - rD * (SD - uD)))
    FG, FD = flux_euler(UG), flux_euler(UD)

    def etoile(U, r, u, p, S):
        fac = r * (S - u) / (S - Se)
        return np.array([fac, fac * Se,
                         fac * (U[2] / r + (Se - u) * (Se + p / (r * (S - u))))])

    FeG = FG + SG * (etoile(UG, rG, uG, pG, SG) - UG)
    FeD = FD + SD * (etoile(UD, rD, uD, pD, SD) - UD)
    return np.where(SG >= 0, FG, np.where(Se >= 0, FeG, np.where(SD > 0, FeD, FD)))


FLUX = {"HLL": flux_hll, "HLLC": flux_hllc}


def minmod(a, b):
    return np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)


def residu_spatial(U, dx, schema, ordre):
    """dU/dt = -(F_{i+1/2} - F_{i-1/2}) / dx.  Ordre 2 : reconstruction MUSCL (minmod) sur (rho, u, p)."""
    W = np.array(cons_vers_prim(U))
    if ordre == 1:
        Wp = np.pad(W, ((0, 0), (1, 1)), mode="edge")
        WL, WR = Wp[:, :-1], Wp[:, 1:]
    else:
        Wp = np.pad(W, ((0, 0), (2, 2)), mode="edge")
        pente = minmod(Wp[:, 1:-1] - Wp[:, :-2], Wp[:, 2:] - Wp[:, 1:-1])
        WL = Wp[:, 1:-2] + 0.5 * pente[:, :-1]
        WR = Wp[:, 2:-1] - 0.5 * pente[:, 1:]
    F = FLUX[schema](prim_vers_cons(*WL), prim_vers_cons(*WR))
    return -(F[:, 1:] - F[:, :-1]) / dx


def resoudre(N, schema, ordre, t_final=T_FINAL):
    """Renvoie x, U final, et la derive de conservation maximale sur TOUT le temps."""
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    G = np.where(x < X0, 1.0, 0.0)
    U = prim_vers_cons(np.where(G, ETAT_G[0], ETAT_D[0]), np.zeros(N),
                       np.where(G, ETAT_G[2], ETAT_D[2]))
    U0_int = U.sum(axis=1) * dx
    flux_net_quantite_mvt = ETAT_G[2] - ETAT_D[2]        # p gauche - p droite (flux aux bords)
    cfl = 0.8 if ordre == 1 else 0.4
    t, derive = 0.0, np.zeros(3)
    while t < t_final:
        r, v, q = cons_vers_prim(U)
        dt = cfl * dx / np.max(np.abs(v) + np.sqrt(GAMMA * q / r))
        if t + dt > t_final:
            dt = t_final - t
        if ordre == 1:
            U = U + dt * residu_spatial(U, dx, schema, 1)
        else:                                              # Runge-Kutta 2 (Heun)
            U1 = U + dt * residu_spatial(U, dx, schema, 2)
            U = 0.5 * (U + U1 + dt * residu_spatial(U1, dx, schema, 2))
        t += dt
        attendu = U0_int + np.array([0.0, flux_net_quantite_mvt * t, 0.0])
        derive = np.maximum(derive, np.abs(U.sum(axis=1) * dx - attendu))
    return x, U, derive


# ================================================================ mesures
def err_L1(a, a_ex, masque=None):
    if masque is not None:
        a, a_ex = a[masque], a_ex[masque]
    return np.sum(np.abs(a - a_ex)) / np.sum(np.abs(a_ex))


def err_L2(a, a_ex, masque=None):
    if masque is not None:
        a, a_ex = a[masque], a_ex[masque]
    return np.sqrt(np.sum((a - a_ex) ** 2) / np.sum(a_ex ** 2))


def ordres(liste):
    return [None] + [np.log2(liste[i - 1] / liste[i]) for i in range(1, len(liste))]


def afficher_tableau(nom, norme, titre, donnees):
    print("=" * 96)
    print(f"{nom} : erreur {norme} relative {titre}")
    print("=" * 96)
    print(f"{'N':>6} | " + " | ".join(f"{v:>9} {'ordre':>6}" for v in VARIABLES))
    print("-" * 96)
    o = {v: ordres(donnees[v]) for v in VARIABLES}
    for k, N in enumerate(MAILLAGES):
        cellules = []
        for v in VARIABLES:
            ordre_txt = "" if o[v][k] is None else f"{o[v][k]:.2f}"
            cellules.append(f"{donnees[v][k]:>9.2e} {ordre_txt:>6}")
        print(f"{N:>6} | " + " | ".join(cellules))
    print()


CONFIGS = [("HLL", 1), ("HLLC", 1), ("HLLC", 2)]
VARIABLES = ["rho", "rho*u", "E"]

if __name__ == "__main__":
    ps, us = etat_etoile()
    x_contact, x_choc = positions_ondes()
    print(f"Verification : p* = {ps:.5f} (0,30313), u* = {us:.5f} (0,92745)")
    print(f"Contact en x = {x_contact:.4f}, choc en x = {x_choc:.4f}")
    print(f"Zones exclues pour l'erreur 'hors choc' : contact +/- {DEMI_LARGEUR_CONTACT}, "
          f"choc +/- {DEMI_LARGEUR_CHOC}\n")

    res = {}
    for schema, ordre in CONFIGS:
        nom = f"{schema} ordre {ordre}"
        glob_L1 = {v: [] for v in VARIABLES}
        hors_L1 = {v: [] for v in VARIABLES}
        glob_L2 = {v: [] for v in VARIABLES}
        hors_L2 = {v: [] for v in VARIABLES}
        deriv = []
        for N in MAILLAGES:
            x, U, derive = resoudre(N, schema, ordre)
            rho_ex, u_ex, p_ex = solution_exacte(x)
            U_ex = prim_vers_cons(rho_ex, u_ex, p_ex)
            masque = (np.abs(x - x_contact) > DEMI_LARGEUR_CONTACT) & \
                     (np.abs(x - x_choc) > DEMI_LARGEUR_CHOC)
            for i, v in enumerate(VARIABLES):
                glob_L1[v].append(err_L1(U[i], U_ex[i]))
                hors_L1[v].append(err_L1(U[i], U_ex[i], masque))
                glob_L2[v].append(err_L2(U[i], U_ex[i]))
                hors_L2[v].append(err_L2(U[i], U_ex[i], masque))
            deriv.append(derive)
        res[nom] = dict(glob_L1=glob_L1, hors_L1=hors_L1, glob_L2=glob_L2, hors_L2=hors_L2, deriv=deriv)

        for titre, donnees in (("GLOBALE", glob_L1), ("HORS zones de choc et de contact", hors_L1)):
            afficher_tableau(nom, "L1", titre, donnees)
        for titre, donnees in (("GLOBALE", glob_L2), ("HORS zones de choc et de contact", hors_L2)):
            afficher_tableau(nom, "L2", titre, donnees)

        print(f"{nom} : derive de conservation MAXIMALE sur tout le temps (absolue)")
        print(f"{'N':>6} | {'masse':>10} | {'quantite mvt':>12} | {'energie':>10}")
        for N, d in zip(MAILLAGES, deriv):
            print(f"{N:>6} | {d[0]:>10.1e} | {d[1]:>12.1e} | {d[2]:>10.1e}")
        print()

    # ------------------------------------------------------------------ figures
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.6))
    xf = np.linspace(0, 1, 1200)
    rho_f, _, _ = solution_exacte(xf)
    axes[0].plot(xf, rho_f, "k--", label="Exacte")
    for (schema, ordre), m in zip(CONFIGS, ("o", "s", "^")):
        x, U, _ = resoudre(200, schema, ordre)
        axes[0].plot(x, U[0], m, ms=3, label=f"{schema} ordre {ordre}")
    axes[0].set_title("Densité à t = 0,2 (N = 200)")
    axes[0].set_xlabel("x")
    axes[0].legend()
    axes[0].grid(True)

    ref = np.array(MAILLAGES, dtype=float)
    for nom, r in res.items():
        axes[1].loglog(MAILLAGES, r["glob_L1"]["rho"], "o-", label=nom)
        axes[2].loglog(MAILLAGES, r["hors_L1"]["rho"], "o-", label=nom)
    axes[1].loglog(ref, res["HLL ordre 1"]["glob_L1"]["rho"][0] * ref[0] / ref, "k:", label="pente -1")
    axes[1].set_title("Erreur L1 sur rho : GLOBALE")
    axes[2].loglog(ref, res["HLL ordre 1"]["hors_L1"]["rho"][0] * ref[0] / ref, "k:", label="pente -1")
    axes[2].loglog(ref, res["HLLC ordre 2"]["hors_L1"]["rho"][0] * (ref[0] / ref) ** 2, "k-.",
                   label="pente -2")
    axes[2].set_title("Erreur L1 sur rho : HORS choc et contact")
    for ax in axes[1:]:
        ax.set_xlabel("N")
        ax.legend(fontsize=8)
        ax.grid(True, which="both", alpha=0.4)
    plt.tight_layout()
    plt.savefig("sod_phase1_complet.png", dpi=120)
    plt.show()
