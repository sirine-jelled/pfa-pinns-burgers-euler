# Euler 1D : tube de Sod
#   1) solution EXACTE du probleme de Riemann (methode de Toro : on resout p*)
#   2) solveurs volumes finis d'ordre 1 : HLL et HLLC
#   3) etude de convergence (N = 100 a 1600) et mesure de l'etalement du contact
#
# Etat de depart (gaz parfait, gamma = 1,4), diaphragme en x = 0,5, temps final t = 0,2 :
#   gauche : rho = 1      u = 0   p = 1
#   droite : rho = 0,125  u = 0   p = 0,1
#
# Question de Mme Jbeli : HLL etale le contact. De combien, et HLLC fait-il mieux ?

import numpy as np
import matplotlib.pyplot as plt

GAMMA = 1.4
X0, T_FINAL = 0.5, 0.2
ETAT_G = (1.0, 0.0, 1.0)        # (rho, u, p)
ETAT_D = (0.125, 0.0, 0.1)


# ===================================================== 1) SOLUTION EXACTE (Toro)
def _f_et_df(p, rhoK, pK, cK):
    """Fonction f_K(p) et sa derivee : choc si p > pK, detente sinon."""
    g = GAMMA
    if p > pK:                                            # choc
        A = 2.0 / ((g + 1.0) * rhoK)
        B = (g - 1.0) / (g + 1.0) * pK
        f = (p - pK) * np.sqrt(A / (p + B))
        df = np.sqrt(A / (B + p)) * (1.0 - (p - pK) / (2.0 * (B + p)))
    else:                                                 # detente
        f = 2.0 * cK / (g - 1.0) * ((p / pK) ** ((g - 1.0) / (2.0 * g)) - 1.0)
        df = (1.0 / (rhoK * cK)) * (p / pK) ** (-(g + 1.0) / (2.0 * g))
    return f, df


def etat_etoile(gauche=ETAT_G, droite=ETAT_D):
    """Pression p* et vitesse u* entre les ondes (Newton sur f_L(p) + f_R(p) + (uR - uL) = 0)."""
    rhoL, uL, pL = gauche
    rhoR, uR, pR = droite
    cL, cR = np.sqrt(GAMMA * pL / rhoL), np.sqrt(GAMMA * pR / rhoR)
    p = max(1e-8, 0.5 * (pL + pR))
    for _ in range(100):
        fL, dfL = _f_et_df(p, rhoL, pL, cL)
        fR, dfR = _f_et_df(p, rhoR, pR, cR)
        p_nouveau = p - (fL + fR + (uR - uL)) / (dfL + dfR)
        p_nouveau = max(p_nouveau, 1e-8)
        if abs(p_nouveau - p) < 1e-12 * 0.5 * (p_nouveau + p):
            p = p_nouveau
            break
        p = p_nouveau
    fL, _ = _f_et_df(p, rhoL, pL, cL)
    fR, _ = _f_et_df(p, rhoR, pR, cR)
    u_etoile = 0.5 * (uL + uR) + 0.5 * (fR - fL)
    return p, u_etoile


def solution_exacte_point(S, gauche=ETAT_G, droite=ETAT_D):
    """Etat (rho, u, p) a la vitesse S = (x - x0) / t."""
    g = GAMMA
    g1, g2 = (g - 1) / (2 * g), (g + 1) / (2 * g)
    g3, g4, g5 = 2 * g / (g - 1), 2 / (g - 1), 2 / (g + 1)
    g6, g7 = (g - 1) / (g + 1), (g - 1) / 2
    rhoL, uL, pL = gauche
    rhoR, uR, pR = droite
    cL, cR = np.sqrt(g * pL / rhoL), np.sqrt(g * pR / rhoR)
    ps, us = etat_etoile(gauche, droite)

    if S <= us:                                           # a gauche du contact
        if ps <= pL:                                      # detente a gauche
            tete = uL - cL
            if S <= tete:
                return rhoL, uL, pL
            c_etoile = cL * (ps / pL) ** g1
            queue = us - c_etoile
            if S > queue:
                return rhoL * (ps / pL) ** (1 / g), us, ps
            u = g5 * (cL + g7 * uL + S)
            c = g5 * (cL + g7 * (uL - S))
            return rhoL * (c / cL) ** g4, u, pL * (c / cL) ** g3
        vitesse_choc = uL - cL * np.sqrt(g2 * ps / pL + g1)       # choc a gauche
        if S <= vitesse_choc:
            return rhoL, uL, pL
        return rhoL * ((ps / pL + g6) / (g6 * ps / pL + 1)), us, ps
    else:                                                 # a droite du contact
        if ps > pR:                                       # choc a droite
            vitesse_choc = uR + cR * np.sqrt(g2 * ps / pR + g1)
            if S >= vitesse_choc:
                return rhoR, uR, pR
            return rhoR * ((ps / pR + g6) / (g6 * ps / pR + 1)), us, ps
        tete = uR + cR                                    # detente a droite
        if S >= tete:
            return rhoR, uR, pR
        c_etoile = cR * (ps / pR) ** g1
        queue = us + c_etoile
        if S <= queue:
            return rhoR * (ps / pR) ** (1 / g), us, ps
        u = g5 * (-cR + g7 * uR + S)
        c = g5 * (cR - g7 * (uR - S))
        return rhoR * (c / cR) ** g4, u, pR * (c / cR) ** g3


def solution_exacte(x, t=T_FINAL):
    S = (x - X0) / t
    etats = np.array([solution_exacte_point(s) for s in S])
    return etats[:, 0], etats[:, 1], etats[:, 2]          # rho, u, p


# ================================================= 2) SOLVEURS VOLUMES FINIS
def prim_vers_cons(rho, u, p):
    return np.array([rho, rho * u, p / (GAMMA - 1) + 0.5 * rho * u ** 2])


def cons_vers_prim(U):
    rho = U[0]
    u = U[1] / rho
    p = (GAMMA - 1) * (U[2] - 0.5 * rho * u ** 2)
    return rho, u, p


def flux_euler(U):
    rho, u, p = cons_vers_prim(U)
    return np.array([rho * u, rho * u ** 2 + p, u * (U[2] + p)])


def flux_hll(UG, UD):
    rG, uG, pG = cons_vers_prim(UG)
    rD, uD, pD = cons_vers_prim(UD)
    cG, cD = np.sqrt(GAMMA * pG / rG), np.sqrt(GAMMA * pD / rD)
    SG = np.minimum(uG - cG, uD - cD)                     # vitesses d'ondes extremes (Davis)
    SD = np.maximum(uG + cG, uD + cD)
    FG, FD = flux_euler(UG), flux_euler(UD)
    F_hll = (SD * FG - SG * FD + SG * SD * (UD - UG)) / (SD - SG)
    return np.where(SG >= 0, FG, np.where(SD <= 0, FD, F_hll))


def flux_hllc(UG, UD):
    rG, uG, pG = cons_vers_prim(UG)
    rD, uD, pD = cons_vers_prim(UD)
    cG, cD = np.sqrt(GAMMA * pG / rG), np.sqrt(GAMMA * pD / rD)
    SG = np.minimum(uG - cG, uD - cD)
    SD = np.maximum(uG + cG, uD + cD)
    # vitesse de l'onde de contact S*
    Se = ((pD - pG + rG * uG * (SG - uG) - rD * uD * (SD - uD))
          / (rG * (SG - uG) - rD * (SD - uD)))
    FG, FD = flux_euler(UG), flux_euler(UD)

    def etat_etoile_K(U, r, u, p, S):
        facteur = r * (S - u) / (S - Se)
        return np.array([facteur,
                         facteur * Se,
                         facteur * (U[2] / r + (Se - u) * (Se + p / (r * (S - u))))])

    UeG = etat_etoile_K(UG, rG, uG, pG, SG)
    UeD = etat_etoile_K(UD, rD, uD, pD, SD)
    FeG = FG + SG * (UeG - UG)
    FeD = FD + SD * (UeD - UD)
    return np.where(SG >= 0, FG,
                    np.where(Se >= 0, FeG, np.where(SD > 0, FeD, FD)))


FLUX = {"HLL": flux_hll, "HLLC": flux_hllc}


def resoudre(N, schema, t_final=T_FINAL, cfl=0.8):
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    rho = np.where(x < X0, ETAT_G[0], ETAT_D[0])
    u = np.where(x < X0, ETAT_G[1], ETAT_D[1])
    p = np.where(x < X0, ETAT_G[2], ETAT_D[2])
    U = prim_vers_cons(rho, u, p)
    t = 0.0
    while t < t_final:
        r, v, q = cons_vers_prim(U)
        dt = cfl * dx / np.max(np.abs(v) + np.sqrt(GAMMA * q / r))
        if t + dt > t_final:
            dt = t_final - t
        Ue = np.concatenate([U[:, :1], U, U[:, -1:]], axis=1)      # bords transmissifs
        F = FLUX[schema](Ue[:, :-1], Ue[:, 1:])
        U = U - dt / dx * (F[:, 1:] - F[:, :-1])
        t += dt
    return x, cons_vers_prim(U), U


# ======================================================== 3) MESURES ET ETUDE
def erreur_L1(a, a_ex):
    return np.sum(np.abs(a - a_ex)) / np.sum(np.abs(a_ex))


def largeur_contact(x, rho):
    """Largeur du contact (de 10 % a 90 % du saut de densite), en distance."""
    ps, us = etat_etoile()
    g1 = (GAMMA - 1) / (2 * GAMMA)
    rho_etG = ETAT_G[0] * (ps / ETAT_G[2]) ** (1 / GAMMA)
    rho_etD = ETAT_D[0] * ((ps / ETAT_D[2] + (GAMMA - 1) / (GAMMA + 1))
                           / ((GAMMA - 1) / (GAMMA + 1) * ps / ETAT_D[2] + 1))
    x_contact = X0 + us * T_FINAL
    masque = np.abs(x - x_contact) < 0.1
    xs, rs = x[masque], rho[masque]
    saut = rho_etG - rho_etD

    def croisement(niveau):                               # 1er x ou rho passe sous 'niveau'
        i = np.argmax(rs < niveau)
        return xs[i - 1] + (niveau - rs[i - 1]) * (xs[i] - xs[i - 1]) / (rs[i] - rs[i - 1])

    return croisement(rho_etG - 0.9 * saut) - croisement(rho_etG - 0.1 * saut)


def contact_stationnaire(schema, N=200, t_final=0.2, cfl=0.8):
    """Test de controle : contact STATIONNAIRE (rho = 1 puis 0,125 ; u = 0 ; p = 1 partout).
    Un bon solveur doit le garder net. On compte les cases a densite intermediaire."""
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    rho = np.where(x < 0.5, 1.0, 0.125)
    U = prim_vers_cons(rho, np.zeros(N), np.ones(N))
    t = 0.0
    while t < t_final:
        r, v, q = cons_vers_prim(U)
        dt = cfl * dx / np.max(np.abs(v) + np.sqrt(GAMMA * q / r))
        if t + dt > t_final:
            dt = t_final - t
        Ue = np.concatenate([U[:, :1], U, U[:, -1:]], axis=1)
        F = FLUX[schema](Ue[:, :-1], Ue[:, 1:])
        U = U - dt / dx * (F[:, 1:] - F[:, :-1])
        t += dt
    rho_final = cons_vers_prim(U)[0]
    return int(np.sum((rho_final > 0.14) & (rho_final < 0.99)))


MAILLAGES = [100, 200, 400, 800, 1600]

if __name__ == "__main__":
    ps, us = etat_etoile()
    print("Verification de la solution exacte (valeurs de reference de Toro) :")
    print(f"   p* = {ps:.5f}  (attendu 0,30313)   u* = {us:.5f}  (attendu 0,92745)")

    resultats = {}
    for schema in FLUX:
        e_rho, e_u, e_p, larg, deriv_masse = [], [], [], [], []
        for N in MAILLAGES:
            x, (rho, u, p), U = resoudre(N, schema)
            rho_ex, u_ex, p_ex = solution_exacte(x)
            e_rho.append(erreur_L1(rho, rho_ex))
            e_u.append(erreur_L1(u, u_ex))
            e_p.append(erreur_L1(p, p_ex))
            larg.append(largeur_contact(x, rho))
            masse_ini = np.sum(np.where(x < X0, ETAT_G[0], ETAT_D[0])) / N
            deriv_masse.append(abs(np.sum(rho) / N - masse_ini))
        resultats[schema] = dict(rho=e_rho, u=e_u, p=e_p, larg=larg)

        print("\n" + "=" * 86)
        print(f"Schema : {schema}  (erreurs L1 relatives, ordre observe entre deux maillages)")
        print("=" * 86)
        print(f"{'N':>6} | {'err rho':>9} {'ordre':>6} | {'err u':>9} {'ordre':>6} | "
              f"{'err p':>9} {'ordre':>6} | {'larg. contact':>13} | {'dérive masse':>12}")
        print("-" * 86)
        for i, N in enumerate(MAILLAGES):
            def ordre(liste):
                return "" if i == 0 else f"{np.log2(liste[i - 1] / liste[i]):.2f}"
            print(f"{N:>6} | {e_rho[i]:>9.2e} {ordre(e_rho):>6} | {e_u[i]:>9.2e} {ordre(e_u):>6} | "
                  f"{e_p[i]:>9.2e} {ordre(e_p):>6} | {larg[i]:>13.4f} | {deriv_masse[i]:>12.1e}")

    print("\nRapport des largeurs de contact HLL / HLLC : "
          + ", ".join(f"N={N}: {a / b:.1f}" for N, a, b in
                      zip(MAILLAGES, resultats['HLL']['larg'], resultats['HLLC']['larg'])))


    print("\nTest de controle : contact STATIONNAIRE (N = 200, t = 0,2)")
    for schema in FLUX:
        print(f"   {schema:5s}: {contact_stationnaire(schema)} cases a densite intermediaire "
              "(0 = contact reste net)")

    # ------------------------------------------------------------------ figures
    N = 400
    x, (rho_h, u_h, p_h), _ = resoudre(N, "HLL")
    _, (rho_c, u_c, p_c), _ = resoudre(N, "HLLC")
    xf = np.linspace(0, 1, 1200)
    rho_ex, u_ex, p_ex = solution_exacte(xf)

    fig, axes = plt.subplots(2, 3, figsize=(16, 8))
    for ax, (nom, ex, h, c) in zip(axes[0], [("densité", rho_ex, rho_h, rho_c),
                                              ("vitesse", u_ex, u_h, u_c),
                                              ("pression", p_ex, p_h, p_c)]):
        ax.plot(xf, ex, "k--", label="Exacte")
        ax.plot(x, h, "o", ms=2.5, label="HLL")
        ax.plot(x, c, "s", ms=2.5, label="HLLC")
        ax.set_title(f"Sod, t = 0,2 (N = {N}) : {nom}")
        ax.set_xlabel("x")
        ax.legend()
        ax.grid(True)

    x_contact = X0 + us * T_FINAL
    axes[1, 0].plot(xf, rho_ex, "k--", label="Exacte")
    axes[1, 0].plot(x, rho_h, "o-", ms=3, label="HLL")
    axes[1, 0].plot(x, rho_c, "s-", ms=3, label="HLLC")
    axes[1, 0].set_xlim(x_contact - 0.1, x_contact + 0.1)
    axes[1, 0].set_ylim(0.2, 0.5)
    axes[1, 0].set_title("Zoom sur le contact (densité)")
    axes[1, 0].set_xlabel("x")
    axes[1, 0].legend()
    axes[1, 0].grid(True)

    for schema, style in (("HLL", "o-"), ("HLLC", "s--")):
        axes[1, 1].loglog(MAILLAGES, resultats[schema]["rho"], style, label=schema)
    ref = np.array(MAILLAGES, dtype=float)
    axes[1, 1].loglog(ref, resultats["HLL"]["rho"][0] * (ref[0] / ref), "k:", label="pente -1")
    axes[1, 1].set_title("Convergence : erreur L1 sur la densité")
    axes[1, 1].set_xlabel("N")
    axes[1, 1].legend()
    axes[1, 1].grid(True, which="both", alpha=0.4)

    for schema, style in (("HLL", "o-"), ("HLLC", "s--")):
        axes[1, 2].loglog(MAILLAGES, resultats[schema]["larg"], style, label=schema)
    axes[1, 2].set_title("Largeur du contact (10 % à 90 %)")
    axes[1, 2].set_xlabel("N")
    axes[1, 2].set_ylabel("largeur")
    axes[1, 2].legend()
    axes[1, 2].grid(True, which="both", alpha=0.4)

    plt.tight_layout()
    plt.savefig("sod_hll_hllc.png", dpi=120)
    plt.show()
