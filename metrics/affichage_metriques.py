import json
from pathlib import Path
import numpy as np


def afficher_bloc_metriques(
    *,
    nu,
    epochs,
    seed,
    regrouper,
    pinn_vs_exacte,
    cible_exacte,
    pinn_vs_ref,
    temps_s,
    metrics_ref,
    metrics_pinn,
    ecart_integrale,
    save_dir=None,
):
    mode = "regroupe" if regrouper else "hasard"

    print("=" * 86)
    print(f"RUN ACTUEL | nu={nu} | epochs={epochs} | seed={seed} | mode={mode}")
    print(
        f"PINN vs exacte={pinn_vs_exacte:.3f} | cible={cible_exacte:.3f} | "
        f"PINN vs ref={pinn_vs_ref:.3f} | temps={temps_s:.1f}s"
    )
    print("-" * 86)
    print(
        "Ref. visqueuse | "
        f"L2_exacte={metrics_ref['L2_exacte']:.3f} | "
        f"L2_ref={metrics_ref['L2_ref']:.3f} | "
        f"larg_10_90={metrics_ref['larg_10_90']:.3f} | "
        f"dep={metrics_ref['dep']:.3f} | "
        f"TV={metrics_ref['TV']:.3f} | "
        f"derive_int={metrics_ref['derive_int']:.4f}"
    )
    print(
        "PINN           | "
        f"L2_exacte={metrics_pinn['L2_exacte']:.3f} | "
        f"L2_ref={metrics_pinn['L2_ref']:.3f} | "
        f"larg_10_90={metrics_pinn['larg_10_90']:.3f} | "
        f"dep={metrics_pinn['dep']:.3f} | "
        f"TV={metrics_pinn['TV']:.3f} | "
        f"derive_int={metrics_pinn['derive_int']:.4f}"
    )

    arr = np.asarray(ecart_integrale, dtype=float)
    if arr.ndim == 0:
        print(f"Ecart integrale (t_final) : {float(arr):.4f}")
    else:
        print(
            f"Ecart integrale : final={arr[-1]:.4f} | "
            f"max={np.max(np.abs(arr)):.4f} | "
            f"rms={np.sqrt(np.mean(arr ** 2)):.4f}"
        )
    print("=" * 86)

    if save_dir is not None:
        out_dir = Path(save_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        payload = {
            "nu": nu,
            "epochs": epochs,
            "seed": seed,
            "mode": mode,
            "pinn_vs_exacte": float(pinn_vs_exacte),
            "cible_exacte": float(cible_exacte),
            "pinn_vs_ref": float(pinn_vs_ref),
            "temps_s": float(temps_s),
            "metrics_ref": {k: float(v) for k, v in metrics_ref.items()},
            "metrics_pinn": {k: float(v) for k, v in metrics_pinn.items()},
            "ecart_integrale": arr.tolist(),
        }
        out_file = out_dir / f"run_nu{nu}_ep{epochs}_seed{seed}_{mode}.json"
        out_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")
