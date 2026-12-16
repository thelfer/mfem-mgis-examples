#!/usr/bin/env python3
"""
Compare the Hertz2D simulation (cylinder on flat, plane strain, third-medium
contact) with the analytical Hertz line-contact solution.

Parameters are read from hertz2D_test.geo (R, void_gap, Hf, W, arc_ratio) and
Hertz2D.cxx (H, te, E_foundation, nu_foundation, E_indenter, nu_indenter); everything can be overridden on the command line.

2D line contact (per unit thickness, plane strain), identical bodies:
    1/E* = (1-nu_f^2)/E_f + (1-nu_i^2)/E_i,   R* = R (cylinder on a plane)
    a^2  = 4 F' R / (pi E*)                (contact half-width)
    p(x) = p0 sqrt(1 - x^2/a^2),  p0 = 2 F' / (pi a) = E* a / (2 R)

The 2D approach is NOT defined without a datum (the displacement of a line load
diverges logarithmically). With the datum at distance d (here: the clamped
base of the foundation, d = Hf; the imposed displacement acts at the cylinder
centre):
    delta = C a^2/R [ 2 ln(2d/a) + 1 ]
        C = 1/4  : derived (Flamant surface displacement, checked numerically)
        C = 1/2  : formula as given by the supervisor
Solving for `a` for a given delta is done with a root finder; then
F' = pi E* a^2 / (4 R).  Both variants are shown.

Model facts:
  * half model (x >= 0) -> physical force = 2 x measured force
  * contact starts at u = gap, so delta = u - gap
  * the force is per unit thickness

Usage:
  python hertz2D_validation.py --force out/force.txt
  python hertz2D_validation.py --avgstress out/avgStress.txt
  python hertz2D_validation.py --force force.txt --avgstress avgStress.txt
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import hertz_validation as hv

PREFACTOR = {"derived": 0.25, "supervisor": 0.5}


# --------------------------------------------------------------------------
# Hertz line contact
# --------------------------------------------------------------------------
def poisson_term(share_f, nuf, nui):
    """Compliance-weighted subsurface Poisson constant -nu/(1-nu)."""
    return -(share_f * (nuf / (1.0 - nuf)) + (1.0 - share_f) * (nui / (1.0 - nui)))


def delta_of_a(a, R, d, variant="derived", c0=1.0):
    """Approach as a function of the contact half-width a."""
    return PREFACTOR[variant] * a**2 / R * (2.0 * np.log(2.0 * d / a) + c0)


def solve_a(delta, R, d, variant="derived", c0=1.0):
    """Implicit solve of delta = delta_of_a(a) for a (scalar or array)."""
    # The analytical expression is monotonic only up to the stationary point d(delta)/da = 0:
    # 2 ln(2d/a) + c0 - 1 = 0  ==>  a_max = 2*d*exp((c0 - 1)/2)
    a_max = 2.0 * d * math.exp((c0 - 1.0) / 2.0)
    delta_max = delta_of_a(a_max, R, d, variant, c0)

    def one(dl):
        if dl <= 0:
            return 0.0
        if dl >= delta_max:
            return float("nan")  # Beyond the validity of the logarithmic expansion
        
        hi = a_max * (1.0 - 1e-9)
        return brentq(lambda a: delta_of_a(a, R, d, variant, c0) - dl, 1e-14, hi, xtol=1e-14)

    return np.vectorize(one, otypes=[float])(np.asarray(delta, dtype=float))

def datum_depth(share_f, Hf, R):
    """Effective datum depth of the log term. Each body contributes
    (1/E_k*)[ln(2 d_k/a) + 1/2]; summing gives ln d_eff = w_f ln Hf + w_i ln R
    with w_f = foundation compliance share (d_i = R: height of the cylinder centre
    above the contact). Rigid indenter -> w_f = 1 -> d_eff = Hf, which is exactly
    the 'rigid disc on a half-plane' case of the supervisor's formula."""
    return math.exp(share_f * math.log(Hf) + (1.0 - share_f) * math.log(R))


def force_of_a(a, R, Estar):
    """F' (per unit length) from the contact half-width."""
    return math.pi * Estar * a**2 / (4.0 * R)


def a_of_force(F, R, Estar):
    return np.sqrt(4.0 * np.clip(F, 0.0, None) * R / (math.pi * Estar))


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", default=None, help="ComputeResultantForceOnBoundary file")
    ap.add_argument("--avgstress", default=None, help="MeanThermodynamicForces file")
    ap.add_argument("--foundation-id", type=int, default=100)
    ap.add_argument("--pyy-component", type=int, default=1)
    ap.add_argument("--geo", default="hertz2D_test.geo")
    ap.add_argument("--cxx", default="Hertz2D.cxx")
    ap.add_argument("--component", type=int, default=None, help="force column (auto)")
    ap.add_argument("--symmetry-factor", type=float, default=2.0,
                    help="physical / model force (half model -> 2)")
    ap.add_argument("--depth", type=float, default=None,
                    help="datum depth d in the log formula (default: from Hf, R and the "
                         "compliance share of the two bodies, see datum_depth)")
    ap.add_argument("--out", default="hertz2D_validation.png")
    ap.add_argument("--no-show", action="store_true")
    for k in ("R", "gap", "E", "nu", "H", "te"):   # E, nu: legacy, set both bodies
        ap.add_argument(f"--{k}", type=float, default=None)
    hv.add_material_args(ap)
    a = ap.parse_args()

    geo = hv.parse_geo(a.geo) if Path(a.geo).exists() else {}
    cxx = hv.parse_cxx(a.cxx) if Path(a.cxx).exists() else {}

    def pick(cli, src, key, name):
        if cli is not None:
            return cli
        if key in src:
            return src[key]
        sys.exit(f"Cannot determine '{name}': pass --{name}")

    R = pick(a.R, geo, "R", "R")
    gap = pick(a.gap, geo, "void_gap", "gap")
    Ef, nuf, Ei, nui = hv.material_params(a, cxx)
    H = pick(a.H, cxx, "H", "H")
    te = pick(a.te, cxx, "te", "te")
    share = hv.foundation_share(Ef, nuf, Ei, nui)
    d = a.depth if a.depth is not None else datum_depth(share, pick(None, geo, "Hf", "depth"), R)
    W = geo.get("W")
    r_tm = R * math.sin(geo.get("arc_ratio", 0.5) * math.pi / 2) if "arc_ratio" in geo else None

    Estar = hv.effective_modulus(Ef, nuf, Ei, nui)
    print(f"R={R}  gap={gap}  H={H}  te={te}  datum depth d={d:.4f}")
    print(f"foundation: E={Ef:.3e} nu={nuf}   indenter: E={Ei:.3e} nu={nui}   "
          f"E*={Estar:.4e}   foundation share = {share:.3f}")

    # ---- force from the simulation (per unit thickness, full cylinder) ----
    series = {}
    if a.force is None and a.avgstress is None:
        a.force = "output/force_top.txt"
    if a.force:
        t_f, f_model, _ = hv.load_force(a.force, a.component)
        series["resultant force (IND_TOP)"] = (t_f, np.abs(f_model) * a.symmetry_factor)
    if a.avgstress:
        if W is None:
            sys.exit("W not found in the .geo (needed for the foundation width)")
        t_a, pyy = hv.load_avgstress(a.avgstress, a.foundation_id, a.pyy_component)
        # F_half = -<P_yy> * V/Hf = -<P_yy> * W  (flat top face, free sides, plane strain)
        series["mean stress (foundation)"] = (t_a, np.abs(pyy) * W * a.symmetry_factor)

    t = next(iter(series.values()))[0]
    u = H * t / te
    delta = u - gap

    # ---- analytical curves -------------------------------------------------
    c0_map = {
        "derived": poisson_term(share, nuf, nui),
        "supervisor": 1.0,  # Retains the supervisor's original formula
    }

    a_h = {v: solve_a(delta, R, d, variant=v, c0=c0_map[v]) for v in PREFACTOR}    
    F_h = {v: force_of_a(a_h[v], R, Estar) for v in PREFACTOR}

    d_max = delta.max()
    print(f"max indentation delta/R = {d_max / R:.3f}")
    for v in PREFACTOR:
        print(f"  [{v:>10}] a/R at end = {a_h[v][-1] / R:.3f}   F' = {F_h[v][-1]:.4e}")
    if d_max / R > 0.05:
        print("[warn] delta/R > 0.05: finite-strain regime, Hertz is a first-order reference.")
    if r_tm is not None and np.nanmax(a_h["derived"]) > r_tm:
        print(f"[warn] contact half-width exceeds the third-medium patch radius {r_tm:.3f}")

    # ---- tables --------------------------------------------------------------
    mask = delta > 0.02 * max(d_max, 1e-30)
    for label, (ts, Fs) in series.items():
        n = min(len(ts), len(t))
        a_fem = a_of_force(Fs[:n], R, Estar)
        print(f"\n[{label}]")
        print(f"{'t':>7} {'delta':>8} {'F_fem':>11} {'a(F_fem)':>9} "
              f"{'F/F_der':>8} {'F/F_sup':>8}")
        for i in np.linspace(0, n - 1, min(10, n)).astype(int):
            rd = Fs[i] / F_h["derived"][i] if F_h["derived"][i] > 0 else float("nan")
            rs = Fs[i] / F_h["supervisor"][i] if F_h["supervisor"][i] > 0 else float("nan")
            print(f"{t[i]:7.3f} {delta[i]:8.4f} {Fs[i]:11.4e} {a_fem[i]:9.4f} {rd:8.3f} {rs:8.3f}")
    if len(series) == 2:
        (_, (_, F1)), (_, (_, F2)) = series.items()
        n = min(len(F1), len(F2))
        mm = mask[:n]
        if mm.any():
            dd = np.abs(F1[:n][mm] / F2[:n][mm] - 1).max()
            print(f"\nconsistency of the two force sources: max difference {100 * dd:.2f} %")
    print("\nDepth-free checks (do not depend on the datum d): a = sqrt(4 F' R/(pi E*)) "
          "and p0 = E* a/(2R)\n -> compare with the FEM pressure profile using "
          "hertz_pressure.py")

    # ---- plots -----------------------------------------------------------------
    import matplotlib
    if a.no_show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    mk = ["o", "s"]
    sty = {"derived": "k-", "supervisor": "k--"}
    for v in PREFACTOR:
        ax[0].plot(np.clip(delta, 0, None) / R, F_h[v], sty[v], label=f"Hertz ({v} formula)")
    for k, (label, (ts, Fs)) in enumerate(series.items()):
        n = min(len(ts), len(t))
        ax[0].plot(np.clip(delta[:n], 0, None) / R, Fs[:n], mk[k % 2], ms=4, mfc="none", label=label)
        a_fem = a_of_force(Fs[:n], R, Estar)
        ax[1].plot(np.clip(delta[:n], 0, None) / R, a_fem / R, mk[k % 2], ms=4, mfc="none",
                   label=f"a from FEM force ({label})")
        m = mask[:n]
        for v in PREFACTOR:
            ax[2].plot(delta[:n][m] / R, Fs[:n][m] / F_h[v][:n][m],
                       mk[k % 2] + ("-" if v == "derived" else "--"), ms=4, mfc="none",
                       label=f"{label} / {v}")
    for v in PREFACTOR:
        ax[1].plot(np.clip(delta, 0, None) / R, a_h[v] / R, sty[v], label=f"Hertz ({v})")
    ax[0].set_xlabel(r"$\delta/R=(u-\mathrm{gap})/R$")
    ax[0].set_ylabel("F' (per unit thickness)")
    ax[0].set_title("Force vs indentation")
    ax[1].set_xlabel(r"$\delta/R$")
    ax[1].set_ylabel("contact half-width a/R")
    ax[1].set_title(r"$a(\delta)$: FEM-inferred vs log formula")
    ax[2].axhline(1, color="k", lw=1)
    ax[2].set_xlabel(r"$\delta/R$")
    ax[2].set_ylabel(r"$F_{FEM}/F_{Hertz}$")
    ax[2].set_title("Ratio (1 = agreement)")
    for x in ax:
        x.grid(alpha=0.3)
        x.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print(f"Figure written to {a.out}")
    if not a.no_show:
        plt.show()


if __name__ == "__main__":
    main()