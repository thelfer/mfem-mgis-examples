#!/usr/bin/env python3
"""
Contact pressure p(r) on the foundation vs the analytical Hertz profile
    p(r) = p0 sqrt(1 - (r/a)^2),   p0 = 3F/(2 pi a^2),   a = (3 F R / 4E*)^(1/3)

The pressure is read from the nodal stress exported by
ParaviewExportIntegrationPointResultsAtNodes: on the flat top face of the
foundation (y = 0) the contact pressure is p = -sigma_yy. All nodes of that
face are used (any azimuth), plotted against r = sqrt(x^2 + z^2); the spread of
the points around a single curve also shows how axisymmetric the solution is.

Works for the 3D (sphere) and 2D (cylinder, plane strain) cases; the dimension is
detected from the mesh (z extent = 0 -> 2D) or given with --dim.
  3D: a = (3 F R / 4E*)^(1/3),  p0 = 3F/(2 pi a^2)
  2D: a = sqrt(4 F' R/(pi E*)), p0 = 2F'/(pi a) = E* a/(2R)   (F' per unit thickness)
In 2D the 'same indentation' curve needs the log formula of hertz2D_validation.py
(datum depth from Hf and the compliance share of the two bodies,
--formula derived|supervisor).

Two Hertz curves are drawn:
  * same force      : a and p0 from the FEM total force F(t)  (pure profile shape)
  * same indentation: from delta = u(t) - gap                  (what a rigid
                      indenter would give; differs by the bulk compliance)

The geometry/material constants come from the .geo / .cxx (see
hertz_validation.py, which this script imports).

Usage:
  python hertz_pressure.py --results out/ResultsAtNodes.pvd --avgstress out/avgStress.txt
  python hertz_pressure.py --results out/ResultsAtNodes.pvd --force force.txt --time 1.0
  python hertz_pressure.py --results some_step.vtu --list      # show arrays
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

import hertz_validation as hv
import hertz2D_validation as h2


def read_mesh(path, time):
    import pyvista as pv
    path = Path(path)
    if path.suffix == ".pvd":
        reader = pv.PVDReader(str(path))
        tv = np.array(reader.time_values)
        t_sel = tv[-1] if time is None else tv[np.argmin(np.abs(tv - time))]
        reader.set_active_time_value(t_sel)
        mesh = reader.read()
    else:
        mesh = pv.read(str(path))
        t_sel = time
    if isinstance(mesh, pv.MultiBlock):
        mesh = mesh.combine()
    return mesh, t_sel


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help=".pvd (time series) or .vtu/.pvtu file")
    ap.add_argument("--array", default=None, help="stress array name (see --list)")
    ap.add_argument("--component", type=int, default=None,
                    help="index of sigma_yy in the array (auto if omitted)")
    ap.add_argument("--time", type=float, default=None, help="time to plot (default: last)")
    ap.add_argument("--list", action="store_true", help="list point-data arrays and exit")
    ap.add_argument("--ymin", type=float, default=0.0,
                    help="include nodes with ymin <= y <= 0 (e.g. -0.02 to use a band just "
                         "below the surface if the surface values are ambiguous)")
    ap.add_argument("--force", default=None)
    ap.add_argument("--avgstress", default=None)
    ap.add_argument("--dim", type=int, choices=(2, 3), default=None)
    ap.add_argument("--formula", choices=("derived", "supervisor"), default="derived",
                    help="2D only: prefactor of the delta(a) log formula")
    ap.add_argument("--geo", default=None, help="default hertz{2,3}D_test.geo")
    ap.add_argument("--cxx", default=None, help="default Hertz{2,3}D.cxx")
    ap.add_argument("--symmetry-factor", type=float, default=None,
                    help="default: 4 (3D quarter model) / 2 (2D half model)")
    ap.add_argument("--foundation-id", type=int, default=100)
    ap.add_argument("--E", type=float, default=None, help="legacy: both bodies")
    ap.add_argument("--nu", type=float, default=None, help="legacy: both bodies")
    hv.add_material_args(ap)
    ap.add_argument("--dump", default=None, metavar="PREFIX",
                    help="write PREFIX_pressure.dat, PREFIX_disp.dat (if --disp-results) and "
                         "PREFIX_params.gp for hertz2D.gp (gnuplot)")
    ap.add_argument("--disp-results", default=None,
                    help=".pvd/.vtu of the displacement export (ParaviewExportResults)")
    ap.add_argument("--disp-array", default=None, help="displacement array name")
    ap.add_argument("--disp-component", type=int, default=1, help="1 = y")
    ap.add_argument("--out", default="hertz_pressure.png")
    ap.add_argument("--no-show", action="store_true")
    a = ap.parse_args()

    mesh, t_sel = read_mesh(a.results, a.time)
    if a.list or a.array is None:
        print("Point-data arrays:")
        for k in mesh.point_data.keys():
            print(f"  {k}: shape {np.asarray(mesh.point_data[k]).shape}")
        if a.list or a.array is None:
            if a.array is None and not a.list:
                print("\nPass --array <name> (the stress field).")
            return
    if a.array not in mesh.point_data:
        sys.exit(f"Array '{a.array}' not found. Use --list.")

    dim = a.dim or (2 if np.ptp(np.asarray(mesh.points)[:, 2]) < 1e-12 else 3)
    a.geo = a.geo or f"hertz{dim}D_test.geo"
    a.cxx = a.cxx or f"Hertz{dim}D.cxx"
    if a.symmetry_factor is None:
        a.symmetry_factor = 4.0 if dim == 3 else 2.0
    print(f"dimension: {dim}D   symmetry factor: {a.symmetry_factor}")
    geo = hv.parse_geo(a.geo)
    cxx = hv.parse_cxx(a.cxx)
    R, gap = geo["R"], geo["void_gap"]
    H, te = cxx["H"], cxx["te"]
    Ef, nuf, Ei, nui = hv.material_params(a, cxx)
    Estar = hv.effective_modulus(Ef, nuf, Ei, nui)
    share = hv.foundation_share(Ef, nuf, Ei, nui)
    print(f"foundation E={Ef:.3e} nu={nuf} | indenter E={Ei:.3e} nu={nui} | "
          f"E*={Estar:.4e} | foundation share={share:.3f}")
    if t_sel is None:
        t_sel = te
    u = H * t_sel / te
    delta = u - gap
    print(f"time = {t_sel:.4f}   u = {u:.4f}   delta = {delta:.4f}  (delta/R = {delta / R:.3f})")

    # ---- total force at this time (to get the 'same force' Hertz curve) ----
    F = None
    if a.force:
        t, f, _ = hv.load_force(a.force)
        F = np.interp(t_sel, t, np.abs(f)) * a.symmetry_factor
    elif a.avgstress:
        t, pyy = hv.load_avgstress(a.avgstress, a.foundation_id, 1)
        W = geo["W"]
        if dim == 3:
            n_theta = int(geo["n_theta"])
            A = 0.5 * n_theta * W**2 * math.sin(0.5 * math.pi / n_theta)
        else:
            A = W          # F_half = -<P_yy> * W  (plane strain, per unit thickness)
        F = np.interp(t_sel, t, np.abs(pyy)) * A * a.symmetry_factor
    if dim == 3:
        a_of_F = lambda F_: (3 * F_ * R / (4 * Estar)) ** (1 / 3)
        p0_of = lambda F_, a_: 3 * F_ / (2 * math.pi * a_**2)
        a_d = float(hv.hertz_contact_radius(delta, R))
        F_d = float(hv.hertz_force(delta, R, Estar))
    else:
        a_of_F = lambda F_: float(h2.a_of_force(F_, R, Estar))
        p0_of = lambda F_, a_: 2 * F_ / (math.pi * a_)
        d_datum = h2.datum_depth(share, geo["Hf"], R)
        a_d = float(h2.solve_a(delta, R, d_datum, a.formula))
        F_d = float(h2.force_of_a(a_d, R, Estar)) if a_d == a_d else float("nan")
        print(f"[2D] delta(a) formula: {a.formula}, datum depth d = {d_datum:.4f}")
    if F is not None:
        a_F = a_of_F(F)
        p0_F = p0_of(F, a_F)
        print(f"FEM force F = {F:.4e}  ->  Hertz(F): a = {a_F:.4f}, p0 = {p0_F:.4e}")
    p0_d = p0_of(F_d, a_d) if a_d > 0 and a_d == a_d else 0.0
    print(f"Hertz(delta): a = {a_d:.4f}, p0 = {p0_d:.4e}, F = {F_d:.4e}")

    # ---- nodal pressure on the foundation top face -------------------------
    pts = np.asarray(mesh.points)
    arr = np.asarray(mesh.point_data[a.array])
    if arr.ndim == 1:
        arr = arr[:, None]
    tol = 1e-6 * R
    sel = (pts[:, 1] >= a.ymin - tol) & (pts[:, 1] <= tol)
    if not sel.any():
        sys.exit("No nodes found at y ~ 0: check the array/mesh.")
    r = np.hypot(pts[sel, 0], pts[sel, 2])
    vals = arr[sel]
    comp = a.component
    if comp is None:
        # at the axis the normal stress is the most compressive component
        comp = int(np.argmin(vals[np.argmin(r)]))
        print(f"[info] array has {arr.shape[1]} components; sigma_yy auto-picked as "
              f"component {comp} (most compressive at the axis). Override: --component")
    p = -vals[:, comp]
    order = np.argsort(r)
    r, p = r[order], p[order]

    r_tm_val = R * math.sin(geo.get("arc_ratio", 0.5) * math.pi / 2)
    r_tm = r_tm_val
    p0_fem = p.max()
    above = r[p > 0.05 * p0_fem]
    a_fem = above.max() if above.size else float("nan")
    print(f"FEM: p_max = {p0_fem:.4e}, contact radius (p > 5% p_max) ~ {a_fem:.4f}")

    # ---- data files for the gnuplot script ---------------------------------
    if a.dump:
        np.savetxt(f"{a.dump}_pressure.dat", np.c_[r, -p],
                   header="x  sigma_yy (FEM, nodes of the foundation top face)")
        print(f"wrote {a.dump}_pressure.dat")
        udat = "none"
        if a.disp_results:
            dmesh, _ = read_mesh(a.disp_results, t_sel)
            if a.disp_array is None or a.disp_array not in dmesh.point_data:
                print("Displacement arrays:", list(dmesh.point_data.keys()))
                sys.exit("Pass a valid --disp-array")
            dp = np.asarray(dmesh.points)
            ds = np.abs(dp[:, 1]) <= tol
            ux = np.hypot(dp[ds, 0], dp[ds, 2])
            uy = np.asarray(dmesh.point_data[a.disp_array])[ds]
            uy = uy[:, a.disp_component] if uy.ndim > 1 else uy
            o = np.argsort(ux)
            np.savetxt(f"{a.dump}_disp.dat", np.c_[ux[o], uy[o]],
                       header="x  u_y (foundation top face, relative to the clamped base)")
            udat = f"{a.dump}_disp.dat"
            print(f"wrote {udat}")
        F_out = F if F is not None else F_d
        with open(f"{a.dump}_params.gp", "w") as g:
            f16 = lambda v: f"{float(v):.16g}"
            g.write("# generated by hertz_pressure.py from the .geo / .cxx / simulation output\n")
            g.write(f"dim = {dim}\nR = {f16(R)}\ngap = {f16(gap)}\nH = {f16(H)}\nte = {f16(te)}\n")
            # 1 = foundation, 2 = indenter
            g.write(f"E1 = {f16(Ef)}\nnu1 = {f16(nuf)}\nE2 = {f16(Ei)}\nnu2 = {f16(nui)}\n")
            g.write(f"t_plot = {f16(t_sel)}\ndelta = {f16(delta)}\n")
            g.write(f"Fp = {f16(F_out)}   # total force per unit thickness (symmetry factor applied)\n")
            g.write(f"r_tm = {f16(r_tm_val)}\nshare_found = {f16(share)}\n")
            g.write(f'pfile = "{a.dump}_pressure.dat"\nufile = "{udat}"\n')
        print(f"wrote {a.dump}_params.gp")

    # ---- plot ----------------------------------------------------------------
    import matplotlib
    if a.no_show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rr = np.linspace(0, 1.6 * max(a_d if a_d == a_d else 0, a_F if F is not None else 0,
                                 a_fem if a_fem == a_fem else 0), 400)
    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.plot(r / R, p, ".", ms=4, alpha=0.7, label=f"FEM (nodes, y=0), {dim}D")
    if F is not None:
        ax.plot(rr / R, p0_F * np.sqrt(np.clip(1 - (rr / a_F) ** 2, 0, None)),
                "k-", label=f"Hertz, same force (a={a_F:.3f})")
    # if a_d > 0 and a_d == a_d:
        # ax.plot(rr / R, p0_d * np.sqrt(np.clip(1 - (rr / a_d) ** 2, 0, None)),
        #         "k--", label=f"Hertz, same indentation (a={a_d:.3f})")
    ax.axvline(r_tm / R, color="r", ls=":", lw=1, label="edge of third-medium patch")
    ax.set_xlim(0, rr.max() / R)
    ax.set_xlabel("r / R")
    ax.set_ylabel("contact pressure  p = -sigma_yy")
    ax.set_title(f"Contact pressure at t = {t_sel:.3f}")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print(f"Figure written to {a.out}")
    if not a.no_show:
        plt.show()


if __name__ == "__main__":
    main()