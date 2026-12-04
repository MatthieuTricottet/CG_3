"""Compléments au modèle jouet : rôle de la richesse de l'hôte, et corrélation R_ij–σ_v.

Exécution depuis la racine de CG_3 : python -m cg3 --all --only claude_analyse_orientation_split (≈ 1 min 15)
Les valeurs citées dans l'article sont écrites dans paper/values/claude_analyse_orientation_split.tex.
"""
import numpy as np
from scipy.stats import spearmanr
import pilote_orientation_jouet as m

from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_analyse_orientation_split", source=__file__)

for shape in ("sphere", "triaxial", "prolate"):
    rng = np.random.default_rng(7)
    d = m.simulate(rng, 10000, 4, shape, 35.0, 0.3)
    rng2 = np.random.default_rng(8)
    sel = (d["rij"] >= 94) & (d["rij"] <= 219)
    cg = d["cg4"].astype(bool)
    print(f"\n=== {shape} ===")
    for richness, label, mask in (("poor", "hôtes à 3 satellites (le CG4 EST le groupe Lim)", d["nsat"] == 3),
                                  ("rich", "hôtes à ≥ 6 satellites", d["nsat"] >= 6)):
        dd = {k: v[mask] for k, v in d.items()}
        est, lo, hi, ncg, nall = m.matched_contrast(dd, "coslos", rng2, nboot=200)
        est2, lo2, hi2, _, _ = m.matched_contrast(dd, "sigv", rng2, nboot=200)
        print(f"  {label:48s}: N_CG4={ncg:5d}/{nall:6d}  Δ|cosθ| = {est:+.3f} [{lo:+.3f};{hi:+.3f}]"
              f"  Δσ_LOS = {est2:+.1f} [{lo2:+.1f};{hi2:+.1f}] km/s")
        VALUES.add_count(f"{shape}_{richness}_ncg4", ncg)
        VALUES.add_estimate(f"{shape}_{richness}_dcos", est, lo, hi, 3)
        VALUES.add_estimate(f"{shape}_{richness}_dsigv", est2, lo2, hi2, 1, note="km/s")
    ctrl = np.ones_like(sel)
    rho = spearmanr(d["rij"], d["sigv"])[0]
    # Corrélation partielle à masse fixée : rangs résiduels après régression sur log M.
    def resid(y, x):
        A = np.column_stack([np.ones_like(x), x])
        return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    rr = spearmanr(resid(np.log10(d["rij"]), d["logm"]), resid(np.log10(d["sigv"] + 1), d["logm"]))[0]
    rr2 = spearmanr(resid(np.log10(d["rij"]), d["nsat"].astype(float)), resid(np.log10(d["sigv"] + 1), d["nsat"].astype(float)))[0]
    print(f"  Control4C : Spearman(R_ij, σ_v) = {rho:+.2f} ; à log M fixé ≈ {rr:+.2f} ; à richesse fixée ≈ {rr2:+.2f}")
    VALUES.add(f"{shape}_spearman_rij_sigv", rho, 2, signed=True)
    VALUES.add(f"{shape}_spearman_at_mass", rr, 2, signed=True)
    VALUES.add(f"{shape}_spearman_at_richness", rr2, 2, signed=True)

VALUES.write()
