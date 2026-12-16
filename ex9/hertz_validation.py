#!/usr/bin/env python3
"""
Compare the Hertz3D simulation (sphere on flat, third-medium contact) with the
analytical Hertz solution.

Parameters are NOT hardcoded: they are read from the files that define the
simulation, so they cannot drift apart:
  * hertz3D_test.geo -> R, void_gap, Hf, W, arc_ratio
  * Hertz3D.cxx      -> H (applied displacement), te, and the elastic constants
                        E_foundation, nu_foundation, E_indenter, nu_indenter
                        (legacy files with a single E / nu are still accepted)

Two sources of the contact force are supported (use one or both):
  --force      force.txt  from ComputeResultantForceOnBoundary (direct)
  --avgstress  avgStress  from MeanThermodynamicForces (no C++ change needed).
               For the FOUNDATION (material 100), with no body force,
               int P_yy dV = int t_y Y dS. Its top face is flat at Y=0 (zero
               lever arm), symmetry planes / outer wall carry no t_y, so only the
               base at Y=-Hf contributes:  F_quarter = -<P_yy> * V / Hf
               = -<P_yy> * A  (A = area of the quarter disc, from W and n_theta).
               Assumes <.> is a reference-volume average of the 1st Piola-Kirchhoff
               stress, component 1 = yy (TFEL order xx yy zz xy yx xz zx yz zy).

Usage:
  python hertz_validation.py                       # defaults below
  python hertz_validation.py --force out/force.txt --geo hertz3D_test.geo \
                             --cxx Hertz3D.cxx --component 1
Any parameter can be overridden on the command line (--R, --gap, --E, ...).

Model facts used (quarter model, symmetry planes x=0 and z=0):
  * the force measured on the model is 1/4 of the physical force -> x4
  * the imposed displacement u(t) = H t/te starts with a gap, so contact only
    starts at u = gap and the Hertz approach is  delta = u - gap
  * sphere on a plane: R* = R,  1/E* = (1-nu_f^2)/E_f + (1-nu_i^2)/E_i
    (foundation f, indenter i; they may now differ)
"""
import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np


# --------------------------------------------------------------------------
# Reading the parameters from the .geo / .cxx files
# --------------------------------------------------------------------------
def _strip_cpp_comments(text):
    return re.sub(r"//.*", "", text)


def parse_geo(path):
    """Evaluate the simple `name = expression;` assignments of a gmsh file."""
    env = {"Pi": math.pi, "Sin": math.sin, "Cos": math.cos,
           "Max": max, "Min": min, "Sqrt": math.sqrt}
    for line in _strip_cpp_comments(Path(path).read_text()).splitlines():
        m = re.match(r"\s*(\w+)\s*=\s*([^;{}]+);", line)
        if not m:
            continue
        try:
            env[m.group(1)] = eval(m.group(2), {"__builtins__": {}}, env)
        except Exception:
            pass  # loop-dependent or non-numeric lines: not needed
    return env


def parse_cxx(path):
    """Read `constexpr auto X = mfem_mgis::real{value};` constants."""
    text = _strip_cpp_comments(Path(path).read_text())
    pat = (r"constexpr\s+(?:const\s+)?auto\s+(\w+)\s*=\s*"
           r"mfem_mgis::real\s*\{\s*([^}]+?)\s*\}")
    return {m.group(1): float(m.group(2)) for m in re.finditer(pat, text)}


# --------------------------------------------------------------------------
# Hertz solution (sphere / plane)
# --------------------------------------------------------------------------
def effective_modulus(E1, nu1, E2, nu2):
    return 1.0 / ((1 - nu1**2) / E1 + (1 - nu2**2) / E2)


def foundation_share(Ef, nuf, Ei, nui):
    """Fraction of the total approach taken by the foundation (compliance ratio).
    0.5 for identical bodies, -> 1 when the indenter is much stiffer."""
    cf, ci = (1 - nuf**2) / Ef, (1 - nui**2) / Ei
    return cf / (cf + ci)


def add_material_args(ap):
    """--E-found --nu-found --E-ind --nu-ind  (--E / --nu set both bodies)."""
    for k in ("E-found", "nu-found", "E-ind", "nu-ind"):
        ap.add_argument(f"--{k}", type=float, default=None)


def material_params(a, cxx):
    """(E_f, nu_f, E_i, nu_i): command line > .cxx constants > legacy E / nu."""
    def pick(cli, legacy_cli, keys, name):
        if cli is not None:
            return cli
        if legacy_cli is not None:
            return legacy_cli
        for k in keys:
            if k in cxx:
                return cxx[k]
        sys.exit(f"Cannot determine '{name}': define it in the .cxx or pass --{name}")
    return (pick(a.E_found, a.E, ("E_foundation", "E"), "E-found"),
            pick(a.nu_found, a.nu, ("nu_foundation", "nu"), "nu-found"),
            pick(a.E_ind, a.E, ("E_indenter", "E"), "E-ind"),
            pick(a.nu_ind, a.nu, ("nu_indenter", "nu"), "nu-ind"))


def hertz_force(delta, R, Estar):
    delta = np.clip(delta, 0.0, None)
    return 4.0 / 3.0 * Estar * math.sqrt(R) * delta**1.5


def hertz_contact_radius(delta, R):
    return np.sqrt(R * np.clip(delta, 0.0, None))


def hertz_delta_from_force(F, R, Estar):
    return (3.0 * np.clip(F, 0.0, None) / (4.0 * Estar * math.sqrt(R))) ** (2.0 / 3.0)


# --------------------------------------------------------------------------
# Reading the force file written by ComputeResultantForceOnBoundary
# --------------------------------------------------------------------------
def load_force(path, component=None):
    rows = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        try:
            rows.append([float(v) for v in line.replace(",", " ").split()])
        except ValueError:
            continue  # header line
    if not rows:
        sys.exit(f"No numeric data found in {path}")
    data = np.array(rows)
    t = data[:, 0]
    forces = data[:, 1:]
    if forces.shape[1] == 1:
        return t, forces[:, 0], 0
    if component is None:
        # the contact force is the dominant component (loading is along y)
        component = int(np.argmax(np.abs(forces[-1])))
        print(f"[info] force file has {forces.shape[1]} components, "
              f"using component {component} (largest). Override: --component")
    return t, forces[:, component], component


def load_avgstress(path, material=100, comp=1):
    """Column of MeanThermodynamicForces for (material, component). The column
    is found from the '# N column: C component ... for material M' header."""
    col = None
    rows = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith("#"):
            m = re.search(r"(\d+)\s+column:\s+(\d+)\s+component.*material\s+(\d+)", line)
            if m and int(m.group(2)) == comp and int(m.group(3)) == material:
                col = int(m.group(1)) - 1          # 0-based
            continue
        if line:
            try:
                rows.append([float(v) for v in line.split()])
            except ValueError:
                pass
    if col is None:
        sys.exit(f"Header of {path} has no component {comp} for material {material}")
    data = np.array(rows)
    return data[:, 0], data[:, col]


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", default="output/force_top.txt",
                    help="force file from ComputeResultantForceOnBoundary")
    ap.add_argument("--avgstress", default=None,
                    help="MeanThermodynamicForces file (force from foundation mean P_yy)")
    ap.add_argument("--foundation-id", type=int, default=100,
                    help="physical volume id of FOUNDATION (default 100)")
    ap.add_argument("--pyy-component", type=int, default=1,
                    help="index of P_yy in the thermodynamic force (default 1)")
    ap.add_argument("--geo", default="hertz3D_test.geo")
    ap.add_argument("--cxx", default="Hertz3D.cxx")
    ap.add_argument("--component", type=int, default=None,
                    help="column of the force vector (0=x,1=y,2=z); auto if omitted")
    ap.add_argument("--symmetry-factor", type=float, default=4.0,
                    help="physical force / force in the model (quarter model -> 4)")
    ap.add_argument("--out", default="hertz_validation.png")
    # optional overrides
    for k in ("R", "gap", "E", "nu", "H", "te"):   # E, nu: legacy, set both bodies
        ap.add_argument(f"--{k}", type=float, default=None)
    add_material_args(ap)
    ap.add_argument("--no-show", action="store_true")
    a = ap.parse_args()

    geo = parse_geo(a.geo) if Path(a.geo).exists() else {}
    cxx = parse_cxx(a.cxx) if Path(a.cxx).exists() else {}

    def pick(cli, src, key, name):
        if cli is not None:
            return cli
        if key in src:
            return src[key]
        sys.exit(f"Cannot determine '{name}': pass --{name if name != 'gap' else 'gap'}")

    R = pick(a.R, geo, "R", "R")
    gap = pick(a.gap, geo, "void_gap", "gap")
    Ef, nuf, Ei, nui = material_params(a, cxx)
    H = pick(a.H, cxx, "H", "H")
    te = pick(a.te, cxx, "te", "te")
    r_tm = geo.get("R", R) * math.sin(geo.get("arc_ratio", 0.5) * math.pi / 2) \
        if "arc_ratio" in geo else None

    Estar = effective_modulus(Ef, nuf, Ei, nui)
    print(f"R={R}  gap={gap}  H={H}  te={te}")
    print(f"foundation: E={Ef:.3e} nu={nuf}   indenter: E={Ei:.3e} nu={nui}   "
          f"E*={Estar:.4e}   foundation share of the approach = "
          f"{foundation_share(Ef, nuf, Ei, nui):.3f}")

    W = geo.get("W", None)
    n_theta = int(geo.get("n_theta", 0)) or None
    series = {}   # label -> (t, F_physical)
    if a.force is None and a.avgstress is None:
        a.force = "output/force_top.txt"
    if a.force:
        t_f, f_model, comp = load_force(a.force, a.component)
        series["resultant force (IND_TOP)"] = (t_f, np.abs(f_model) * a.symmetry_factor)
    if a.avgstress:
        if W is None:
            sys.exit("W not found in the .geo (needed for the foundation area)")
        t_a, pyy = load_avgstress(a.avgstress, a.foundation_id, a.pyy_component)
        # quarter disc made of n_theta flat wedges (the mesh is polygonal)
        if n_theta:
            A = 0.5 * n_theta * W**2 * math.sin(0.5 * math.pi / n_theta)
        else:
            A = 0.25 * math.pi * W**2
        # F_quarter = -<P_yy> A  -> physical force x symmetry factor
        series["mean stress (foundation)"] = (t_a, np.abs(pyy) * A * a.symmetry_factor)
        print(f"[info] foundation area (quarter) A = {A:.5f}")

    t = next(iter(series.values()))[0]
    u = H * t / te                      # imposed displacement of IND_TOP
    delta = u - gap                     # Hertz approach (contact starts at u = gap)
    F_h = hertz_force(delta, R, Estar)
    a_h = hertz_contact_radius(delta, R)
    F_fem = next(iter(series.values()))[1]

    # ---- sanity checks on the validity of the analytic reference ----------
    d_max = delta.max()
    print(f"max indentation delta/R = {d_max / R:.3f}   "
          f"max contact radius a/R = {a_h.max() / R:.3f}")
    if d_max / R > 0.1:
        print("[warn] delta/R > 0.1: finite-strain regime, Hertz (small strain, "
              "half-space) is only a first-order reference.")
    if r_tm is not None and a_h.max() > r_tm:
        print(f"[warn] Hertz contact radius {a_h.max():.3f} exceeds the third-medium "
              f"patch radius {r_tm:.3f}: contact leaves the meshed void region.")

    # ---- table -------------------------------------------------------------
    mask = delta > 0.02 * max(d_max, 1e-30)
    for label, (ts, Fs) in series.items():
        n = min(len(ts), len(t))
        print(f"\n[{label}]")
        print(f"{'t':>8} {'u':>9} {'delta':>9} {'F_fem':>12} {'F_hertz':>12} {'ratio':>7}")
        for i in np.linspace(0, n - 1, min(10, n)).astype(int):
            r = Fs[i] / F_h[i] if F_h[i] > 0 else float("nan")
            print(f"{t[i]:8.3f} {u[i]:9.4f} {delta[i]:9.4f} {Fs[i]:12.4e} {F_h[i]:12.4e} {r:7.3f}")
        m = mask[:n]
        if m.any():
            err = np.abs(Fs[:n][m] / F_h[:n][m] - 1)
            print(f"mean |F_fem/F_hertz - 1| over contact steps: {100 * err.mean():.1f} %")
    if len(series) == 2:
        (l1, (_, F1)), (l2, (_, F2)) = series.items()
        n = min(len(F1), len(F2))
        mm = mask[:n]
        if mm.any():
            d = np.abs(F1[:n][mm] / F2[:n][mm] - 1).max()
            print(f"\nconsistency of the two force sources: max difference {100 * d:.2f} %")

    # ---- plots -------------------------------------------------------------
    import matplotlib
    if a.no_show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    markers = ["o", "s"]

    dd = np.linspace(0, max(d_max, 1e-12), 300)
    ax[0].plot(dd / R, hertz_force(dd, R, Estar), "k-", label="Hertz")
    ax[1].plot(u / R, F_h, "k-", label="Hertz")
    for k, (label, (ts, Fs)) in enumerate(series.items()):
        n = min(len(ts), len(t))
        mk = markers[k % 2]
        ax[0].plot(np.clip(delta[:n], 0, None) / R, Fs[:n], mk, ms=4, mfc="none", label=label)
        ax[1].plot(u[:n] / R, Fs[:n], mk, ms=4, mfc="none", label=label)
        m = mask[:n]
        ax[2].plot(delta[:n][m] / R, Fs[:n][m] / F_h[:n][m], mk + "-", ms=4, mfc="none", label=label)
    ax[0].axvline(0, color="grey", lw=0.5)
    ax[0].set_xlabel(r"$\delta / R = (u - \mathrm{gap})/R$")
    ax[0].set_ylabel("Total contact force F")
    ax[0].set_title("Force vs indentation")
    ax[0].legend()
    ax[0].grid(alpha=0.3)

    ax[1].axvline(gap / R, color="r", ls="--", lw=1, label="gap closes")
    ax[1].set_xlabel("Imposed displacement u / R")
    ax[1].set_ylabel("F")
    ax[1].set_title("Force vs imposed displacement")
    ax[1].legend()
    ax[1].grid(alpha=0.3)

    ax[2].axhline(1, color="k", lw=1)
    ax[2].set_xlabel(r"$\delta / R$")
    ax[2].set_ylabel(r"$F_{FEM} / F_{Hertz}$")
    ax[2].set_title("Ratio (1 = perfect agreement)")
    ax[2].legend()
    ax[2].grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print(f"\nFigure written to {a.out}")
    if not a.no_show:
        plt.show()


if __name__ == "__main__":
    main()