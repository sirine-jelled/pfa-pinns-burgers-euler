# Burgers 1D (volumes finis) : Rusanov (type Lax-Friedrichs) contre Godunov
# + etude de convergence en maillage, N = 100, 200, 400, 800, 1600
#
# Equation : u_t + (u*u/2)_x = 0   (non visqueuse)
#
# Deux cas tests :
#   CAS 1 : solution LISSE (onde sinusoidale, periodique, avant la formation du choc)
#           -> sert a verifier l'ORDRE de convergence du schema (attendu : environ 1)
#   CAS 2 : CHOC (u = 1 pour x < 0,3 puis u = 0, jusqu'a t = 0,4)
#           -> solution exacte connue : le choc avance a la vitesse 0,5
#
# Ordre observe entre deux maillages : p = log2( erreur(N) / erreur(2N) )

import numpy as np
import matplotlib.pyplot as plt


# ------------------------------------------------------------------- les flux
def flux(u):
    return 0.5 * u * u


def flux_rusanov(uG, uD):
    """Moyenne des flux + terme de lissage (version locale de Lax-Friedrichs)."""
    a = np.maximum(np.abs(uG), np.abs(uD))
    return 0.5 * (flux(uG) + flux(uD)) - 0.5 * a * (uD - uG)


def flux_godunov(uG, uD):
    """Flux de Godunov exact pour Burgers (flux convexe).
    - uG <= uD (detente) : on prend le minimum de f entre uG et uD (0 si 0 est entre les deux)
    - uG >  uD (choc)    : on prend le maximum de f entre uD et uG
    """
    fG, fD = flux(uG), flux(uD)
    detente = np.where((uG <= 0.0) & (uD >= 0.0), 0.0, np.minimum(fG, fD))
    choc = np.maximum(fG, fD)
    return np.where(uG <= uD, detente, choc)


FLUX = {"Rusanov": flux_rusanov, "Godunov": flux_godunov}


# ---------------------------------------------------------------- le solveur
def avancer(u0, dx, t_final, schema, periodique, cfl=0.8):
    u = u0.copy()
    t = 0.0
    while t < t_final:
        dt = cfl * dx / max(np.max(np.abs(u)), 1e-12)
        if t + dt > t_final:
            dt = t_final - t
        if periodique:
            ue = np.concatenate(([u[-1]], u, [u[0]]))     # cases fantomes periodiques
        else:
            ue = np.concatenate(([u[0]], u, [u[-1]]))     # cases fantomes recopiees
        F = FLUX[schema](ue[:-1], ue[1:])
        u = u - dt / dx * (F[1:] - F[:-1])
        t += dt
    return u


# --------------------------------------------------------------- les cas tests
def cas_lisse(N, schema, t_final=0.3):
    """u0 = 0,5 + 0,25 sin(2 pi x). Le choc se forme a t = 1/(2 pi 0,25) = 0,637."""
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    u0 = 0.5 + 0.25 * np.sin(2 * np.pi * x)
    u = avancer(u0, dx, t_final, schema, periodique=True)
    # solution exacte par les caracteristiques : x = xi + t*u0(xi)  ->  on cherche xi
    xi = x.copy()
    for _ in range(60):                                    # methode de Newton
        g = xi + t_final * (0.5 + 0.25 * np.sin(2 * np.pi * xi)) - x
        dg = 1.0 + t_final * 0.25 * 2 * np.pi * np.cos(2 * np.pi * xi)
        xi = xi - g / dg
    u_ex = 0.5 + 0.25 * np.sin(2 * np.pi * xi)
    return x, u, u_ex


def cas_choc(N, schema, t_final=0.4):
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    u0 = np.where(x < 0.3, 1.0, 0.0)
    u = avancer(u0, dx, t_final, schema, periodique=False)
    u_ex = np.where(x < 0.3 + 0.5 * t_final, 1.0, 0.0)
    return x, u, u_ex


def erreurs(u, u_ex):
    e1 = np.sum(np.abs(u - u_ex)) / np.sum(np.abs(u_ex))                 # L1 relative
    e2 = np.linalg.norm(u - u_ex) / np.linalg.norm(u_ex)                 # L2 relative
    return e1, e2


# --------------------------------------------------------------- l'etude
MAILLAGES = [100, 200, 400, 800, 1600]


def etude(nom_cas, fonction_cas):
    print("\n" + "=" * 78)
    print(nom_cas)
    print("=" * 78)
    resultats = {}
    for schema in FLUX:
        e1s, e2s = [], []
        for N in MAILLAGES:
            x, u, u_ex = fonction_cas(N, schema)
            e1, e2 = erreurs(u, u_ex)
            e1s.append(e1)
            e2s.append(e2)
        resultats[schema] = (e1s, e2s)
        print(f"\nSchema : {schema}")
        print(f"{'N':>6} | {'erreur L1':>10} | {'ordre L1':>8} | {'erreur L2':>10} | {'ordre L2':>8}")
        print("-" * 56)
        for i, N in enumerate(MAILLAGES):
            o1 = "" if i == 0 else f"{np.log2(e1s[i-1] / e1s[i]):.2f}"
            o2 = "" if i == 0 else f"{np.log2(e2s[i-1] / e2s[i]):.2f}"
            print(f"{N:>6} | {e1s[i]:>10.2e} | {o1:>8} | {e2s[i]:>10.2e} | {o2:>8}")
    return resultats


if __name__ == "__main__":
    res_lisse = etude("CAS 1 : solution lisse (onde sinusoidale, t = 0,3)", cas_lisse)
    res_choc = etude("CAS 2 : choc (u = 1 puis 0, t = 0,4)", cas_choc)

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))

    # (a) courbes d'erreur
    for schema, style in (("Rusanov", "o-"), ("Godunov", "s--")):
        axes[0].loglog(MAILLAGES, res_lisse[schema][0], style, label=f"{schema}, cas lisse (L1)")
        axes[0].loglog(MAILLAGES, res_choc[schema][0], style, label=f"{schema}, choc (L1)")
    ref = np.array(MAILLAGES, dtype=float)
    axes[0].loglog(ref, res_lisse["Godunov"][0][0] * (ref[0] / ref), "k:", label="pente -1")
    axes[0].set_xlabel("N (nombre de cases)")
    axes[0].set_ylabel("erreur L1 relative")
    axes[0].set_title("Convergence en maillage")
    axes[0].legend(fontsize=7)
    axes[0].grid(True, which="both", alpha=0.4)

    # (b) le choc, N = 100
    x, u_r, u_ex = cas_choc(100, "Rusanov")
    _, u_g, _ = cas_choc(100, "Godunov")
    xf = np.linspace(0, 1, 2000)
    axes[1].plot(xf, np.where(xf < 0.5, 1.0, 0.0), "k--", label="Exacte")
    axes[1].plot(x, u_r, "o-", ms=3, label="Rusanov")
    axes[1].plot(x, u_g, "s-", ms=3, label="Godunov")
    axes[1].set_xlim(0.35, 0.65)
    axes[1].set_title("Choc a t = 0,4 (N = 100), zoom")
    axes[1].set_xlabel("x")
    axes[1].legend()
    axes[1].grid(True)

    # (c) cas lisse, N = 100
    x, u_r, u_ex = cas_lisse(100, "Rusanov")
    _, u_g, _ = cas_lisse(100, "Godunov")
    axes[2].plot(x, u_ex, "k--", label="Exacte")
    axes[2].plot(x, u_r, "o-", ms=3, label="Rusanov")
    axes[2].plot(x, u_g, "s-", ms=3, label="Godunov")
    axes[2].set_title("Cas lisse a t = 0,3 (N = 100)")
    axes[2].set_xlabel("x")
    axes[2].legend()
    axes[2].grid(True)

    plt.tight_layout()
    plt.savefig("burgers_godunov_convergence.png", dpi=120)
    plt.show()
