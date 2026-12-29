import numpy as np


def erreur_L2(u, u_ref):
    """Erreur L2 relative."""
    u = np.asarray(u, dtype=float)
    u_ref = np.asarray(u_ref, dtype=float)
    return float(np.linalg.norm(u - u_ref) / (np.linalg.norm(u_ref) + 1e-12))


def largeur_choc_10_90(x, u):
    """Distance entre 10 % et 90 % du saut (largeur effective du choc)."""
    x = np.asarray(x, dtype=float)
    u = np.asarray(u, dtype=float)
    u_min, u_max = float(np.min(u)), float(np.max(u))
    amp = u_max - u_min
    if amp < 1e-8:
        return 0.0
    u10 = u_min + 0.1 * amp
    u90 = u_min + 0.9 * amp
    x10 = x[np.argmin(np.abs(u - u10))]
    x90 = x[np.argmin(np.abs(u - u90))]
    return float(abs(x90 - x10))


def indice_oscillation(u, u_min_ref=0.0, u_max_ref=1.0):
    """Retourne (depassement, variation_totale)."""
    u = np.asarray(u, dtype=float)
    depassement = max(0.0, float(np.max(u)) - u_max_ref) + max(0.0, u_min_ref - float(np.min(u)))
    var_totale = float(np.sum(np.abs(np.diff(u))))
    return depassement, var_totale


def _integrale(u, x):
    integ = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    return float(integ(u, x))


def derive_integrale(x, u, u0):
    """Dérive relative de l'intégrale par rapport à l'état initial u0."""
    i0 = _integrale(u0, x)
    it = _integrale(u, x)
    return abs(it - i0) / (abs(i0) + 1e-12)


def ecart_integrale_relatif(x, u_pinn, u_ref):
    """Écart relatif d'intégrale entre PINN et référence à un instant donné."""
    i_ref = _integrale(u_ref, x)
    i_pinn = _integrale(u_pinn, x)
    return round(abs(i_pinn - i_ref) / (abs(i_ref) + 1e-12), 4)


def afficher_metriques_comparatives(xc, u_ex, u_ref200, u_pinn, u0_c=None):
    if u0_c is None:
        u0_c = np.where(xc < 0.3, 1.0, 0.0)

    print("\n--- 4 METRIQUES UNIFIEES (comparaison sur xc) ---")
    for nom, u_courbe in [("Ref. visqueuse", u_ref200), ("PINN", u_pinn)]:
        l2_ex = erreur_L2(u_courbe, u_ex)
        l2_ref = erreur_L2(u_courbe, u_ref200)
        larg = largeur_choc_10_90(xc, u_courbe)
        dep, tv = indice_oscillation(u_courbe)
        deriv = derive_integrale(xc, u_courbe, u0_c)
        print(
            f"{nom:15s} | L2_exacte={l2_ex:.3f} | L2_ref={l2_ref:.3f} | "

            f"larg_10_90={larg:.3f} | dep={dep:.3f} | TV={tv:.3f} | derive_int={deriv:.4f}"
        )

    def suivi_integrale_temporel(times, x, u_pred_t, u_ref_t):
    """Suit l'integrale spatiale de u au cours du temps et sa derive vs t0."""
    times = np.asarray(times, dtype=float)
    x = np.asarray(x, dtype=float)
    u_pred_t = np.asarray(u_pred_t, dtype=float)
    u_ref_t = np.asarray(u_ref_t, dtype=float)

    int_pred = np.array([_integrale(u_pred_t[k], x) for k in range(len(times))])
    int_ref = np.array([_integrale(u_ref_t[k], x) for k in range(len(times))])

    ecart_abs = np.abs(int_pred - int_ref)
    denom = np.where(np.abs(int_ref) > 1e-12, np.abs(int_ref), np.nan)
    ecart_rel = ecart_abs / denom
    derive_t0 = int_pred - int_pred[0]

    return {
        "t": times,
        "int_pred": int_pred,
        "int_ref": int_ref,
        "ecart_abs": ecart_abs,
        "ecart_rel": ecart_rel,
        "derive_t0": derive_t0,
        "max_ecart": float(np.nanmax(ecart_abs)),
        "ecart_final": float(ecart_abs[-1]),
    }

    print("Ecart integrale :", ecart_integrale_relatif(xc, u_pinn, u_ref200))
