# PINN pour Burgers avec la viscosite nu en parametre
#
# Pour chaque nu (0,01 ; 0,005 ; 0,001), le script :
#   1) calcule la solution VISQUEUSE de reference (solveur volumes finis tres fin)
#   2) entraine un PINN qui resout  u_t + u*u_x = nu*u_xx
#   3) compare le PINN a la solution exacte NON visqueuse ET a la reference visqueuse
#   4) affiche un tableau avec la "cible" (erreur d'une solution visqueuse parfaite)
#      et le temps d'entrainement
#
# Reglages a modifier dans la section CONFIGURATION.

import time
import numpy as np
import matplotlib.pyplot as plt
import torch
import torch.nn as nn

# ---------------------------------------------------------------- CONFIGURATION
NUS = [0.01, 0.005, 0.001]                 # viscosites a tester
N_REF = {0.01: 1000, 0.005: 1000, 0.001: 2000}   # cases du solveur de reference
EPOCHS = 3000                              # nombre d'epoques (Adam)
SEED = 42                                  # graine aleatoire (a varier : 0, 1, 2...)
REGROUPER = False                          # True : points regroupes pres du choc (idee de Mao)
T_FINAL = 0.4

N_IC, N_BC, N_COL = 400, 200, 4000         # points : condition initiale, bords, collocation
POIDS = 10.0                               # poids de la condition initiale et des bords

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")


# ------------------------------------------- Solution exacte et reference visqueuse
def solution_exacte(x, t):
    """Burgers NON visqueux : le choc avance a la vitesse (1 + 0) / 2 = 0,5."""
    return np.where(x < 0.3 + 0.5 * t, 1.0, 0.0)


def burgers_visqueux_ref(nu, N, t_final=T_FINAL, cfl=0.8):
    """Solution visqueuse de reference (volumes finis, flux de Rusanov + viscosite)."""
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    u = np.where(x < 0.3, 1.0, 0.0)
    t = 0.0
    while t < t_final:
        dt = min(cfl * dx / max(np.max(np.abs(u)), 1e-12), 0.4 * dx * dx / nu)
        if t + dt > t_final:
            dt = t_final - t
        ue = np.concatenate(([1.0], u, [0.0]))        # u = 1 a gauche, u = 0 a droite
        uG, uD = ue[:-1], ue[1:]
        a = np.maximum(np.abs(uG), np.abs(uD))
        F = 0.25 * (uG**2 + uD**2) - 0.5 * a * (uD - uG) - nu * (uD - uG) / dx
        u = u - dt / dx * (F[1:] - F[:-1])
        t += dt
    return x, u


def erreur_L2(u, u_ref):
    return np.linalg.norm(u - u_ref) / np.linalg.norm(u_ref)


# ------------------------------------------------------------------------ Le PINN
class PINN(nn.Module):
    def __init__(self, layers=(2, 64, 64, 64, 1)):
        super().__init__()
        mods = []
        for i in range(len(layers) - 1):
            mods.append(nn.Linear(layers[i], layers[i + 1]))
            if i < len(layers) - 2:
                mods.append(nn.Tanh())
        self.net = nn.Sequential(*mods)

    def forward(self, x, t):
        return self.net(torch.cat([x, t], dim=1))


def residu(model, x, t, nu):
    """Residu de l'equation : u_t + u*u_x - nu*u_xx (on veut 0)."""
    x.requires_grad_(True)
    t.requires_grad_(True)
    u = model(x, t)
    u_x, u_t = torch.autograd.grad(u, [x, t], torch.ones_like(u), create_graph=True)
    u_xx = torch.autograd.grad(u_x, x, torch.ones_like(u_x), create_graph=True)[0]
    return u_t + u * u_x - nu * u_xx


def points_collocation(n):
    """Points de collocation : uniformes, ou regroupes pres du choc si REGROUPER."""
    t = torch.rand(n, 1, device=device) * T_FINAL
    x = torch.rand(n, 1, device=device)
    if REGROUPER:
        n_pres = n // 2                                   # la moitie pres du choc
        x_choc = 0.3 + 0.5 * t[:n_pres]                   # position approximative du choc
        x_pres = x_choc + 0.05 * torch.randn(n_pres, 1, device=device)
        x[:n_pres] = torch.clamp(x_pres, 0.0, 1.0)
    return x, t


def entrainer(nu):
    torch.manual_seed(SEED)
    np.random.seed(SEED)
    model = PINN().to(device)

    # condition initiale (t = 0) et bords (x = 0 et x = 1)
    x_ic = torch.rand(N_IC, 1, device=device)
    t_ic = torch.zeros_like(x_ic)
    u_ic = (x_ic < 0.3).float()
    t_bc = torch.rand(N_BC, 1, device=device) * T_FINAL
    x_bc0, u_bc0 = torch.zeros_like(t_bc), torch.ones_like(t_bc)
    x_bc1, u_bc1 = torch.ones_like(t_bc), torch.zeros_like(t_bc)

    optimiseur = torch.optim.Adam(model.parameters(), lr=1e-3)
    debut = time.time()
    for epoch in range(1, EPOCHS + 1):
        x_col, t_col = points_collocation(N_COL)
        optimiseur.zero_grad()
        loss_pde = torch.mean(residu(model, x_col, t_col, nu) ** 2)
        loss_ic = torch.mean((model(x_ic, t_ic) - u_ic) ** 2)
        loss_bc = (torch.mean((model(x_bc0, t_bc) - u_bc0) ** 2)
                   + torch.mean((model(x_bc1, t_bc) - u_bc1) ** 2))
        loss = loss_pde + POIDS * loss_ic + POIDS * loss_bc
        loss.backward()
        optimiseur.step()
        if epoch % 500 == 0:
            print(f"  nu={nu} | epoque {epoch:4d} | perte={loss.item():.3e} "
                  f"(pde={loss_pde.item():.2e}, ic={loss_ic.item():.2e}, bc={loss_bc.item():.2e})")
    duree = time.time() - debut
    return model, duree


def predire(model, x_np):
    model.eval()
    with torch.no_grad():
        x_t = torch.tensor(x_np, dtype=torch.float32, device=device).unsqueeze(1)
        t_t = torch.full_like(x_t, T_FINAL)
        return model(x_t, t_t).squeeze(1).cpu().numpy()


# ------------------------------------------------------------------------ Programme
if __name__ == "__main__":
    print("Device :", device, "| graine :", SEED, "| points regroupes :", REGROUPER)
    xc = (np.arange(200) + 0.5) / 200                 # 200 points de comparaison
    u_ex = solution_exacte(xc, T_FINAL)

    resultats = []
    fig, axes = plt.subplots(1, len(NUS), figsize=(5 * len(NUS), 4), sharey=True)
    axes = np.atleast_1d(axes)

    for ax, nu in zip(axes, NUS):
        print(f"\n=== nu = {nu} ===")
        x_ref, u_ref = burgers_visqueux_ref(nu, N_REF[nu])
        u_ref200 = np.interp(xc, x_ref, u_ref)
        cible = erreur_L2(u_ref200, u_ex)             # erreur d'une solution visqueuse PARFAITE

        model, duree = entrainer(nu)
        u_pinn = predire(model, xc)
        err_exacte = erreur_L2(u_pinn, u_ex)          # PINN vs solution non visqueuse
        err_visq = erreur_L2(u_pinn, u_ref200)        # PINN vs solution visqueuse de reference
        resultats.append((nu, err_exacte, cible, err_visq, duree))

        x_fin = np.linspace(0, 1, 2000)
        ax.plot(x_fin, solution_exacte(x_fin, T_FINAL), "k--", label="Exacte (nu = 0)")
        ax.plot(xc, u_ref200, "-", label="Reference visqueuse")
        ax.plot(xc, u_pinn, "-", linewidth=2, label="PINN")
        ax.set_title(f"nu = {nu}")
        ax.set_xlabel("x")
        ax.grid(True)
    axes[0].set_ylabel("u")
    axes[0].legend()
    plt.tight_layout()
    plt.savefig("burgers_pinn_nu.png", dpi=120)
    plt.show()

    print("\n" + "=" * 86)
    print(f"{'nu':>6} | {'PINN vs exacte':>14} | {'CIBLE (visq. parfaite)':>22} | "
          f"{'PINN vs ref. visq.':>18} | {'temps (s)':>9}")
    print("-" * 86)
    for nu, e1, cible, e2, duree in resultats:
        print(f"{nu:>6} | {e1:>14.3f} | {cible:>22.3f} | {e2:>18.3f} | {duree:>9.1f}")
    print("=" * 86)
    print("Lecture : si 'PINN vs exacte' est proche de la CIBLE, le PINN suit bien le choc visqueux.")
    print("          'PINN vs ref. visq.' mesure directement l'ecart du PINN a SA propre equation.")
