# Example 9: Third-Medium Contact Mechanics (`ex9`)

This example demonstrates frictionless self-contact and multibody contact using
the third-medium contact (TMC) formulation with element-centroid deformation-gradient
regularization (Faltus et al., 2026) implemented in `mfem-mgis` and MFront.

The surrounding void (third medium) is modeled with a compressible neo-Hookean
hyperelastic law (`ThirdMediumContactHyperElasticBehaviour.mfront`) augmented by
`Faltus2026RegularizedIsotropicBehaviourIntegrator`, which adds the element-wise
penalization $W_{\text{reg}}(\underline{F}, \bar{\underline{F}}) = \frac{\alpha}{2}(\underline{F} - \bar{\underline{F}}) : (\underline{F} - \bar{\underline{F}})$
against the deformation gradient $\bar{\underline{F}}$ evaluated at the element
centroid (element mean), preventing spurious void distortion during gap closure
while transferring compressive contact tractions across the closing interface.

---

## Directory Contents

### Simulation Drivers
- `BendingTest.cxx` — 2D plane-strain cantilever / beam bending onto a rigid
  block (`Elasticity` + `ThirdMediumContactHyperElasticBehaviour`). Default mesh:
  `bending.msh`.
- `BendingTest3D.cxx` — 3D beam bending contact benchmark. Default mesh:
  `bending3D_thin.msh`.
- `CShapeContact.cxx` — 2D C-shape self-contact benchmark. Default mesh:
  `point_load_approx_full.msh`.
- `Hertz2D.cxx` — 2D plane-strain cylinder-on-flat Hertz validation benchmark
  (`ElasticityHertz`, `E_foundation = 210e9`, `E_indenter = 2100e9`, `nu = 0.3`).
  Default mesh: `hertz2D_test.msh`.
- `Hertz3D.cxx` — 3D quarter-symmetry sphere-on-flat Hertz validation benchmark
  (`ElasticityHertz`, `E_foundation = 210e9`, `E_indenter = 2100e9`, `nu = 0.3`).
  Default mesh: `hertz3D_test.msh`.
- `ThirdMediumUtils.hxx`, `ThirdMediumUtils.cxx` — Shared CLI parser, solver and
  preconditioner setup, additional convergence criterion integration, and
  per-step iteration/memory CSV logging (`iteration_metrics.csv`).

### MFront Material Behaviours
- `ThirdMediumContactHyperElasticBehaviour.mfront` — Compressible neo-Hookean
  void law with optional prediction stiffening near compression ($J < J_{\text{crit}}$)
  and `@Parameter alpha_tangent` / `J0` controls.
- `Elasticity.mfront` — Finite-strain Hencky elasticity (`@StrainMeasure Hencky`)
  exporting `StressExport`, `JacobiExport`, and `StressYY`.
- `ElasticityHertz.mfront` — Small-strain isotropic elasticity used by `Hertz2D`
  and `Hertz3D` for quantitative comparison against analytical Hertz theory.

### Meshes & Geometry
Curated meshes and source scripts are organized under `meshes/`:
- `meshes/beam_bending/` — `bending.msh`, `bending_cushion.msh`,
  `bending_quad.msh`, `bending_quad_regular.msh`, `bending_adapted.msh`,
  `bending3D.msh`, `bending3D_thin.msh`, `bending3D_quad.msh`,
  `bending3D_refined.msh`, `bending3D_tetrahedral.msh`, HPC structured scaling
  meshes (`bending3D_quad_v2_medium_ref.msh`, `bending3D_quad_v2.msh`,
  `bending3D_quad_v2_high.msh`), convergence meshes (`mesh_ref0..3.msh`), `.geo`
  sources (including `bending3D_quad_v2.geo` and high-order
  `bending3D_quad_v2_order.geo`), and `dgibi_files/`.
- `meshes/cshape/` — `cshape.msh`, `cshape_full.msh`, `cshape_full_regular.msh`,
  `point_load_approx.msh`, `point_load_approx_full.msh`, and `.geo` sources.
- `meshes/hertz/` — `hertz2D_test.msh`, `hertz3D_test.msh`,
  `hertz3D_test_refined.msh`, void-thickness/domain variants, and `.geo` sources.

### Post-Processing & Validation Scripts
- `hertz2D_validation.py` — Compares `Hertz2D` force / average-stress curves
  against 2D analytical Hertz theory (`output/force_top.txt` or `--avgstress`).
  Requires `numpy`, `scipy`, and `matplotlib`.
- `hertz_validation.py` — Compares `Hertz3D` against 3D analytical Hertz theory
  and provides geometry/material parsing utilities (`numpy`, `scipy`, `matplotlib`).
- `hertz_pressure.py` — Compares 2D/3D contact pressure distributions with Hertz
  theory (`pyvista`, `numpy`, `scipy`, `matplotlib`).
- `hertz2D.gp`, `hertz3D.gp` — Gnuplot comparison scripts for Hertz benchmarks.
- `visualize_displacements.py` — ParaView (`pvpython`) displacement rendering and
  animation helper.
- `linear_iterations.py` — Summarizes and plots `iteration_metrics.csv`
  (`numpy`, `matplotlib`).

---

## Building

### As part of `mfem-mgis-examples`
Follow the top-level `mfem-mgis-examples` CMake build; CMake automatically checks
for `MFEMMGIS/NonLinearSolvers/AbstractAdditionalConvergenceCriterion.hxx`, builds
`src/libBehaviour.so` via `mfront --obuild --interface=generic`, stages meshes and
scripts into the build directory, and registers CTest targets.

### Standalone Build
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Both in-tree and standalone builds respect `MFEM_MGIS_EXAMPLES_TEST_MODE`:
- `auto` / `full`: runs the full-step CTest benchmarks (`BendingTest`,
  `BendingTest3D`, `CShapeContact`, `Hertz2D`, `Hertz3D`).
- `restricted`: runs reduced-time smoke tests (`-te 0.1 -ns 5` in 2D,
  `-te 0.06 -ns 3` in 3D, preserving `dt = 0.02`) for fast CI validation.

```bash
cmake -S . -B build -DMFEM_MGIS_EXAMPLES_TEST_MODE=restricted
```

### Regenerating Meshes
Requires Gmsh (`.geo` -> `.msh`):
```bash
gmsh -2 meshes/hertz/geo_files/hertz2D_test.geo -o meshes/hertz/msh_files/hertz2D_test.msh
gmsh -3 meshes/hertz/geo_files/hertz3D_test.geo -o meshes/hertz/msh_files/hertz3D_test.msh
gmsh -3 meshes/beam_bending/geo_files/bending3D_quad_v2.geo -o meshes/beam_bending/msh_files/bending3D_quad_v2_custom.msh
```

---

## Running Simulations

All binaries should be executed from the build directory (where `src/libBehaviour.so`
and the staged `.msh` files live). Set `OMP_NUM_THREADS=1` when running with MPI.
Run any executable with `--help` for the complete list of compiled flags and defaults.

### Quick Examples
```bash
cd build

# 2D Beam Bending (2 MPI ranks, direct MUMPS solver, full ParaView + node outputs)
OMP_NUM_THREADS=1 mpirun -n 2 ./BendingTest -pp 1

# 2D Beam Bending with HyprePCG + BoomerAMG iterative solver and dynamic criteria
OMP_NUM_THREADS=1 mpirun -n 2 ./BendingTest -s 6 -p 0 -st 0.7 -vg 1 -vt 1 -va 1

# 3D Beam Bending (4 MPI ranks, direct MUMPS solver, final-step ParaView output)
OMP_NUM_THREADS=1 mpirun -n 4 ./BendingTest3D -m bending3D_thin.msh -pp 2

# C-Shape Self-Contact (default point_load_approx_full.msh, or cshape_full_regular.msh)
OMP_NUM_THREADS=1 mpirun -n 2 ./CShapeContact -pp 1

# 2D and 3D Hertz Benchmarks
OMP_NUM_THREADS=1 mpirun -n 2 ./Hertz2D -pp 1
OMP_NUM_THREADS=1 mpirun -n 4 ./Hertz3D -pp 1
```

*(Note: for 3D regularized contact, direct `MUMPS` (`-s 0`) is the most robust
out of the box; iterative solvers such as `HyprePCG` (`-s 6 -p 0`) with tight
`-t 1e-12` tolerances should be paired with dynamic tolerance `-vt 1` or a looser `-t`.)*

### Key CLI Options (`--help` lists all options and defaults)
| Flag | Long Option | Default | Description |
| --- | --- | --- | --- |
| `-m` | `--mesh` | test default | Input `.msh` file path |
| `-o` | `--order` | `1` | Finite element polynomial order |
| `-r` | `--refinement` | `0` | Uniform mesh refinement level |
| `-ns` | `--nbsteps` | `-1` | Number of load steps (`-1` uses test case default) |
| `-te` | `--end-time` | `-1` | End simulation time (`-1` uses test case default) |
| `-s` | `--solver` | `0` | Linear solver (`0`: `MUMPSSolver`, `1`: `CGSolver`, `2`: `GMRESSolver`, `3`: `BiCGSTABSolver`, `4`: `MINRESSolver`, `5`: `SLISolver`, `6`: `HyprePCG`, `7`: `HypreGMRES`, `8`: `HypreFGMRES`) |
| `-p` | `--preconditioner` | `-1` | Preconditioner (`-1`: none, `0`: `HypreBoomerAMG`, `1`: `HypreEuclid`, `2`: `HypreILU`, `3`: `HypreParaSails`, `4`: `HypreDiagScale`) |
| `-k` | `--krylov-dimension` | `200` | Max Krylov dimension for GMRES solvers |
| `-ilu` | `--ilu-level-of-fill` | `1` | Fill level (`> 0`) for `HypreILU` |
| `-st` | `--strong-threshold` | `0.25` | Strong connection threshold in `[0, 1]` for `HypreBoomerAMG` |
| `-n` | `--newton-iterations` | `100` | Max Newton iterations per time step |
| `-i` | `--linear-iterations` | `-1` | Max linear solver iterations (`-1` uses solver default) |
| `-t` | `--tolerance` | `1e-12` | Tolerance for iterative linear solvers |
| `-nt` | `--nonlinear-tolerance` | `1e-06` | Relative tolerance for the nonlinear Newton solver |
| `-g` | `--gamma` | `5e-07` | Third-medium stiffness contrast factor |
| `-a` | `--alpha` | `1e+11` | Faltus (2026) centroid deformation-gradient penalization coefficient |
| `-po` | `--prediction-operator` | `ELASTIC` | Step prediction: `ELASTIC`, `SECANT`, `TANGENT`, or `LAST_ITERATE_OPERATOR` |
| `-vg` | `--variable-gamma` | `0` | Dynamic continuation on gamma (`0`: off, non-zero: on) |
| `-vt` | `--variable-tolerance` | `0` | Dynamic continuation on linear tolerance (`0`: off, non-zero: on) |
| `-va` | `--variable-alpha` | `0` | Dynamic tangent stiffening on iteration 0 (`0`: off, non-zero: on) |
| `-v` | `--verbosity` | `0` | Solver verbosity (`0`: low, `1`: detailed) |
| `-d` | `--output-dir` | `output/` | Output directory for ParaView, CSV, and performance files |
| `-l` | `--library` | `src/libBehaviour.so` | Path to compiled MFront behaviour library |
| `-pp` | `--post-processing` | `0` | Output mode (`0`: off, `1`: per step; `BendingTest3D` also supports `2`: final step only) |

---

## Post-Processing & Validation

Outputs are written inside the configured output directory (`output/` by default):
- `iteration_metrics.csv` — Per-step nonlinear and linear iteration counts,
  step times, and memory checkpoints.
- `run.status`, `unknowns.status`, `*.perf` — Solver completion status and profiling.
- `displacements/`, `displacements3D/`, `hertz2D_disp/`, `hertz3D_disp/`,
  `ResultsAtNodes/`, `ResultsAtNodesVoid/`, `CauchyStress/` — ParaView (`.pvd`)
  field and nodal exports (depending on driver and `-pp`).
- `force.txt`, `force_boundary.txt`, `force_top.txt`, `force_bot.txt`,
  `displacement-bottom.txt`, `avgStress` — Boundary resultants and curves
  (full displacement values in `displacement-bottom.txt` require `mfem-mgis` built
  with GSLIB interpolation support).

### Hertz Analytical Validation
After running `Hertz2D` or `Hertz3D`:
```bash
python3 hertz2D_validation.py --avgstress output/avgStress --no-show
python3 hertz_validation.py --avgstress output/avgStress --no-show
python3 hertz_pressure.py --results output/ResultsAtNodes/ResultsAtNodes.pvd \
  --array StressYY --avgstress output/avgStress --no-show
```
Use `--force output/force_top.txt` to compare against boundary resultant forces as well,
or both flags together.

### Linear Iteration Statistics & ParaView Rendering
```bash
python3 linear_iterations.py --dir output --no-show
pvpython visualize_displacements.py output/displacements/displacements.pvd
```
