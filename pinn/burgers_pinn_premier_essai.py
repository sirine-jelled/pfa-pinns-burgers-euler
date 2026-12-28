import torch
import torch.nn as nn
import numpy as np
import matplotlib.pyplot as plt

# Reproductibilite & device (GPU Colab si dispo, sinon CPU)
torch.manual_seed(42)
np.random.seed(42)
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print("Device :", device)

# --- 1) Reference volumes finis (ton solveur) ---
def flux(u):
    return 0.5 * u * u

def solveur_fv(N=200, t_final=0.4, cfl=0.8):
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    u = np.where(x < 0.3, 1.0, 0.0)
    t = 0.0
    while t < t_final:
        dt = cfl * dx / max(np.max(np.abs(u)), 1e-12)
        if t + dt > t_final:
            dt = t_final - t
        u_ext = np.concatenate(([u[0]], u, [u[-1]]))
        uG, uD = u_ext[:-1], u_ext[1:]
        a = np.maximum(np.abs(uG), np.abs(uD))
        F = 0.5 * (flux(uG) + flux(uD)) - 0.5 * a * (uD - uG)
        u = u - dt / dx * (F[1:] - F[:-1])
        t += dt
    return x, u

def solution_exacte(x, t):
    return np.where(x < 0.3 + 0.5 * t, 1.0, 0.0)

t_final = 0.4
x_fv, u_fv = solveur_fv(N=200, t_final=t_final)

# --- 2) Reseau PINN ---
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

model = PINN().to(device)
nu = 0.01  # petite viscosite artificielle pour aider le PINN autour du choc

# --- 3) Points d'entrainement ---
N_ic = 400     # condition initiale t = 0
N_bc = 200     # bords x = 0 et x = 1
N_col = 4000   # points intérieurs (EDP)

x_ic = torch.rand(N_ic, 1, device=device)
t_ic = torch.zeros_like(x_ic)
u_ic = (x_ic < 0.3).float()

t_bc = torch.rand(N_bc, 1, device=device) * t_final
x_bc0 = torch.zeros_like(t_bc)
u_bc0 = torch.ones_like(t_bc)
x_bc1 = torch.ones_like(t_bc)
u_bc1 = torch.zeros_like(t_bc)

def pde_residual(model, x, t):
    x.requires_grad_(True)
    t.requires_grad_(True)
    u = model(x, t)
    grads = torch.autograd.grad(u, [x, t], torch.ones_like(u), create_graph=True)
    u_x, u_t = grads[0], grads[1]
    u_xx = torch.autograd.grad(u_x, x, torch.ones_like(u_x), create_graph=True)[0]
    return u_t + u * u_x - nu * u_xx

# --- 4) Entrainement (Adam) ---
optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)
epochs = 2500

for epoch in range(1, epochs + 1):
    x_col = torch.rand(N_col, 1, device=device)
    t_col = torch.rand(N_col, 1, device=device) * t_final

    optimizer.zero_grad()
    res = pde_residual(model, x_col, t_col)
    loss_pde = torch.mean(res ** 2)

    loss_ic = torch.mean((model(x_ic, t_ic) - u_ic) ** 2)
    loss_bc = (
        torch.mean((model(x_bc0, t_bc) - u_bc0) ** 2)
        + torch.mean((model(x_bc1, t_bc) - u_bc1) ** 2)
    )

    loss = loss_pde + 10.0 * loss_ic + 10.0 * loss_bc
    loss.backward()
    optimizer.step()

    if epoch % 500 == 0:
        print(
            f"Epoch {epoch:4d} | loss={loss.item():.4e} "
            f"(pde={loss_pde.item():.4e}, ic={loss_ic.item():.4e}, bc={loss_bc.item():.4e})"
        )

# --- 5) Evaluation & comparaison a t = 0.4 ---
model.eval()
with torch.no_grad():
    x_t = torch.tensor(x_fv, dtype=torch.float32, device=device).unsqueeze(1)
    t_t = torch.full_like(x_t, t_final)
    u_pinn = model(x_t, t_t).squeeze(1).cpu().numpy()

u_ex = solution_exacte(x_fv, t_final)
err_fv = np.linalg.norm(u_fv - u_ex) / np.linalg.norm(u_ex)
err_pinn = np.linalg.norm(u_pinn - u_ex) / np.linalg.norm(u_ex)
print(f"Erreur L2 relative FV (N=200) : {err_fv:.3f}")
print(f"Erreur L2 relative PINN        : {err_pinn:.3f}")

x_fin = np.linspace(0, 1, 2000)
plt.figure(figsize=(8, 4))
plt.plot(x_fin, solution_exacte(x_fin, t_final), "k--", label="Solution exacte")
plt.plot(x_fv, u_fv, "-", label=f"Volumes finis (err={err_fv:.3f})")
plt.plot(x_fv, u_pinn, "-", linewidth=2, label=f"PINN nu={nu} (err={err_pinn:.3f})")
plt.xlabel("x")
plt.ylabel("u")
plt.title(f"Burgers : FV vs PINN a t = {t_final}")
plt.legend()
plt.grid(True)
plt.savefig("burgers_pinn.png", dpi=120)
plt.show()
