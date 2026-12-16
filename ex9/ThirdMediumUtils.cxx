#include "ThirdMediumUtils.hxx"

#include <sys/resource.h>
#include <sys/time.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

#ifdef MFEM_USE_MPI
#include <mpi.h>
#endif

#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/ExitStatus.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Simulation.hxx"

#ifdef MFEM_MGIS_HAS_ADDITIONAL_CONVERGENCE_CRITERION
#include "MFEMMGIS/NonLinearSolvers/AbstractAdditionalConvergenceCriterion.hxx"

namespace {

  // Dynamically tightens the iterative linear solver tolerance inside Newton
  // iterations (inexact Newton continuation).
  struct AdditionalConvergenceCriterionTolerance final
      : mfem_mgis::AbstractAdditionalConvergenceCriterion {
    mfem_mgis::NonLinearEvolutionProblem& problem;
    mfem_mgis::Context& ctx;
    mfem_mgis::real lin_sol_tolerance_0;
    mfem_mgis::real ls_tolerance;
    mfem_mgis::Parameters params;
    thirdmedium_utils::TestParameters& p;

    AdditionalConvergenceCriterionTolerance(
        mfem_mgis::NonLinearEvolutionProblem& prob,
        mfem_mgis::Context& c,
        mfem_mgis::real l_0,
        mfem_mgis::real lst,
        mfem_mgis::Parameters par,
        thirdmedium_utils::TestParameters& tp)
        : problem(prob),
          ctx(c),
          lin_sol_tolerance_0(l_0),
          ls_tolerance(lst),
          params(std::move(par)),
          p(tp) {}

    ~AdditionalConvergenceCriterionTolerance() override = default;

    void updateLinearSolverTolerance() {
      auto or_die = ctx.getFatalFailureHandler();
      if (p.solver > 0 && p.solver <= 8) {
        if (p.solver <= 5) {
          params.replaceOrInsert("RelativeTolerance", ls_tolerance);
          params.replaceOrInsert("AbsoluteTolerance", ls_tolerance);
        } else {
          params.replaceOrInsert("Tolerance", ls_tolerance);
        }
        if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
          std::cout << "Updating Tolerance value of " << p.solver_name
                    << " with " << ls_tolerance << "\n";
        }
        problem.setLinearSolver(ctx, p.solver_name, params) | or_die;
      }
    }

    void helper() noexcept override {
      ls_tolerance = lin_sol_tolerance_0;
      updateLinearSolverTolerance();
      reset();
    }

    void reset() noexcept override {
      constexpr double factor = 100.0;
      ls_tolerance = factor * lin_sol_tolerance_0;
      updateLinearSolverTolerance();
    }

    [[nodiscard]] std::optional<bool> check(
        mfem_mgis::Context&, const CheckArguments& carg) noexcept override {
      if (!carg.converged) {
        return false;
      }
      if (ls_tolerance <= lin_sol_tolerance_0) {
        return true;
      }
      constexpr double divisor = 10.0;
      ls_tolerance = (ls_tolerance / divisor <= lin_sol_tolerance_0)
                         ? lin_sol_tolerance_0
                         : ls_tolerance / divisor;
      updateLinearSolverTolerance();
      return false;
    }
  };

  // Continuation on the third-medium stiffness contrast gamma: starts stiffer
  // and relaxes back to the target bulk and shear moduli.
  struct AdditionalConvergenceCriterionGamma final
      : mfem_mgis::AbstractAdditionalConvergenceCriterion {
    mfem_mgis::NonLinearEvolutionProblem& problem;
    mfem_mgis::Context& ctx;
    mfem_mgis::real bulk_modulus_0;
    mfem_mgis::real shear_modulus_0;
    mfem_mgis::real bulkm;
    mfem_mgis::real shearm;
    std::vector<std::string> materials;

    AdditionalConvergenceCriterionGamma(mfem_mgis::NonLinearEvolutionProblem& p,
                                        mfem_mgis::Context& c,
                                        mfem_mgis::real b_0,
                                        mfem_mgis::real s_0,
                                        mfem_mgis::real bm,
                                        mfem_mgis::real sm,
                                        std::vector<std::string> mats)
        : problem(p),
          ctx(c),
          bulk_modulus_0(b_0),
          shear_modulus_0(s_0),
          bulkm(bm),
          shearm(sm),
          materials(std::move(mats)) {}

    ~AdditionalConvergenceCriterionGamma() override = default;

    void setMaterialProperties() {
      auto or_die = ctx.getFatalFailureHandler();
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::cout << "Value setMatProp: " << bulkm << " and " << shearm << "\n";
      }
      for (const auto& n : materials) {
        auto& m = problem.getMaterial(ctx, n, 0) | or_die;
        mgis::behaviour::setMaterialProperty(ctx, m.s0, "BulkModulus", bulkm) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, m.s1, "BulkModulus", bulkm) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, m.s0, "ShearModulus",
                                             shearm) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, m.s1, "ShearModulus",
                                             shearm) |
            or_die;
      }
    }

    void helper() noexcept override {
      bulkm = bulk_modulus_0;
      shearm = shear_modulus_0;
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::cout << "Value helper: " << bulkm << " and " << shearm << "\n";
      }
      setMaterialProperties();
    }

    void reset() noexcept override {
      constexpr int factor = 3000;
      bulkm = factor * bulk_modulus_0;
      shearm = factor * shear_modulus_0;
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::cout << "Value reset: " << bulkm << " and " << shearm << "\n";
      }
      setMaterialProperties();
    }

    [[nodiscard]] std::optional<bool> check(
        mfem_mgis::Context&, const CheckArguments& carg) noexcept override {
      if (!carg.converged) {
        return false;
      }
      if (bulkm <= bulk_modulus_0) {
        return true;
      }
      constexpr double divisor = 50.0;
      bulkm = (bulkm / divisor <= bulk_modulus_0) ? bulk_modulus_0
                                                  : bulkm / divisor;
      shearm = (shearm / divisor <= shear_modulus_0) ? shear_modulus_0
                                                     : shearm / divisor;
      setMaterialProperties();
      return false;
    }
  };

  // One-shot tangent stiffening on Newton iteration 0 (and after line-search
  // halving), snapping back to the exact consistent tangent for iter 1+.
  struct AdditionalConvergenceCriterionTangentAlpha final
      : mfem_mgis::AbstractAdditionalConvergenceCriterion {
    mfem_mgis::NonLinearEvolutionProblem& problem;
    mfem_mgis::Context& ctx;
    mfem_mgis::real alpha_max;
    mfem_mgis::real j0;
    mfem_mgis::real snap_threshold;
    mfem_mgis::real alpha_current;
    int prev_iter;
    std::vector<std::string> materials;

    AdditionalConvergenceCriterionTangentAlpha(
        mfem_mgis::NonLinearEvolutionProblem& p,
        mfem_mgis::Context& c,
        mfem_mgis::real a_max,
        mfem_mgis::real j0_val,
        mfem_mgis::real snap_tol,
        std::vector<std::string> mats)
        : problem(p),
          ctx(c),
          alpha_max(a_max),
          j0(j0_val),
          snap_threshold(snap_tol),
          alpha_current(0.0),
          prev_iter(0),
          materials(std::move(mats)) {
      setJ0(j0);
    }

    ~AdditionalConvergenceCriterionTangentAlpha() override = default;

    void setJ0(const mfem_mgis::real val) noexcept {
      j0 = val;
      auto or_die = ctx.getFatalFailureHandler();
      for (const auto& n : materials) {
        auto& m = problem.getMaterial(ctx, n, 0) | or_die;
        mgis::behaviour::setParameter(m.b, "J0", j0);
      }
    }

    void setAlpha(const mfem_mgis::real val) noexcept {
      alpha_current = (val < snap_threshold) ? mfem_mgis::real{0} : val;
      auto or_die = ctx.getFatalFailureHandler();
      for (const auto& n : materials) {
        auto& m = problem.getMaterial(ctx, n, 0) | or_die;
        mgis::behaviour::setParameter(m.b, "alpha_tangent", alpha_current);
      }
    }

    void helper() noexcept override {
      prev_iter = 0;
      setAlpha(0.0);
    }

    void reset() noexcept override {
      prev_iter = 0;
      setJ0(j0);
      setAlpha(alpha_max);  // Applied to iter 0 only
    }

    [[nodiscard]] std::optional<bool> check(
        mfem_mgis::Context&, const CheckArguments& carg) noexcept override {
      if (carg.converged) {
        prev_iter = 0;
        setAlpha(0.0);
        return true;
      }

      const bool had_halving = (carg.iter > 0) && (carg.iter > prev_iter + 1);
      prev_iter = carg.iter;

      // Iter 0 already used alpha_max; snap to exact tangent for iter 1+,
      // re-arming for a single shot only if line-search halving occurred.
      setAlpha(had_halving ? alpha_max : mfem_mgis::real{0});
      return false;
    }
  };

}  // anonymous namespace
#endif

namespace thirdmedium_utils {

  void setup_additional_convergence_criteria(
      mfem_mgis::NonLinearEvolutionProblem& mechanics,
      mfem_mgis::Context& ctx,
      TestParameters& p,
      mfem_mgis::Parameters& solver_parameters,
      double bulk_modulus,
      double shear_modulus,
      std::vector<std::string> materials) {
#ifdef MFEM_MGIS_HAS_ADDITIONAL_CONVERGENCE_CRITERION
    auto& solv = mechanics.getSolver();

    if (p.variable_gamma != 0) {
      auto cv_crit_gamma =
          std::make_unique<AdditionalConvergenceCriterionGamma>(
              mechanics, ctx, bulk_modulus, shear_modulus, bulk_modulus,
              shear_modulus, materials);
      solv.addAdditionalConvergenceCriterion(std::move(cv_crit_gamma));
    }

    if (p.variable_tolerance != 0) {
      auto cv_crit_tolerance =
          std::make_unique<AdditionalConvergenceCriterionTolerance>(
              mechanics, ctx, p.tolerance, p.tolerance, solver_parameters, p);
      solv.addAdditionalConvergenceCriterion(std::move(cv_crit_tolerance));
    }

    if (p.variable_tangent_alpha != 0) {
      auto cv_crit_alpha =
          std::make_unique<AdditionalConvergenceCriterionTangentAlpha>(
              mechanics, ctx,
              /*alpha_max=*/10.0,
              /*j0=*/0.2,
              /*snap_threshold=*/0.25, std::move(materials));
      solv.addAdditionalConvergenceCriterion(std::move(cv_crit_alpha));
    }
#else
    if (p.variable_gamma != 0 || p.variable_tolerance != 0 ||
        p.variable_tangent_alpha != 0) {
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::cerr << "WARNING: Additional convergence criteria (-vg, -vt, -va) "
                     "are not supported by this version of MFEM-MGIS. "
                     "Proceeding without them.\n";
      }
    }
#endif
  }

  std::array<long, 3> get_memory_checkpoint() {
    rusage obj{};
    [[maybe_unused]] const int rc = getrusage(RUSAGE_SELF, &obj);
    assert((rc == 0) && "error: getrusage has failed");
    std::array<long, 3> res{obj.ru_maxrss, obj.ru_maxrss, obj.ru_maxrss};
#ifdef MFEM_USE_MPI
    long local_rss = obj.ru_maxrss;
    MPI_Reduce(&local_rss, &res[0], 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_rss, &res[1], 1, MPI_LONG, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_rss, &res[2], 1, MPI_LONG, MPI_MIN, 0, MPI_COMM_WORLD);
#endif
    return res;
  }

  void print_memory_footprint(const std::string& msg) {
    const auto mem = get_memory_checkpoint();
    int nprocs = 1;
#ifdef MFEM_USE_MPI
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
#endif
    const double sum = static_cast<double>(mem[0]) * 1e-6;
    const double max = static_cast<double>(mem[1]) * 1e-6;
    const double min = static_cast<double>(mem[2]) * 1e-6;
    const double mean = sum / nprocs;

    mfem_mgis::Profiler::Utils::Message(
        msg, " memory footprint: sum = ", sum, " GB | ", "max = ", max,
        " GB | ", "min = ", min, " GB | ", "mean = ", mean, " GB | ");
  }

  mfem::OptionsParser parse_options(TestParameters& p, int argc, char** argv) {
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&p.mesh_file, "-m", "--mesh", "Mesh file to use.");
    args.AddOption(&p.order, "-o", "--order",
                   "Finite element order (polynomial degree).");
    args.AddOption(&p.refinement, "-r", "--refinement",
                   "Uniform refinement level of the mesh.");
    args.AddOption(&p.nbsteps, "-ns", "--nbsteps",
                   "Number of time steps (-1 uses the test case default).");
    args.AddOption(&p.end_time, "-te", "--end-time",
                   "End simulation time (-1 uses the test case default).");
    args.AddOption(
        &p.solver, "-s", "--solver",
        "Linear solver index (default: 0 = MUMPSSolver).\n"
        "  Direct   : 0 = MUMPSSolver\n"
        "  Iterative: 1 = CGSolver, 2 = GMRESSolver, 3 = BiCGSTABSolver,\n"
        "             4 = MINRESSolver, 5 = SLISolver, 6 = HyprePCG,\n"
        "             7 = HypreGMRES, 8 = HypreFGMRES");
    args.AddOption(
        &p.preconditioner, "-p", "--preconditioner",
        "Preconditioner index (default: -1 = none).\n"
        "  0 = HypreBoomerAMG, 1 = HypreEuclid, 2 = HypreILU,\n"
        "  3 = HypreParaSails, 4 = HypreDiagScale");
    args.AddOption(&p.k_dim, "-k", "--krylov-dimension",
                   "Maximum Krylov subspace dimension for GMRES solvers.");
    args.AddOption(&p.ilu_level_of_fill, "-ilu", "--ilu-level-of-fill",
                   "Level of fill (> 0) for the HypreILU preconditioner.");
    args.AddOption(
        &p.strong_threshold, "-st", "--strong-threshold",
        "Strong connection threshold in [0, 1] for HypreBoomerAMG.");
    args.AddOption(&p.newton_iterations, "-n", "--newton-iterations",
                   "Maximum number of Newton iterations per time step.");
    args.AddOption(
        &p.linear_iterations, "-i", "--linear-iterations",
        "Maximum iterations for iterative linear solvers (-1 = solver default).");
    args.AddOption(&p.gamma, "-g", "--gamma",
                   "Third-medium stiffness contrast factor.");
    args.AddOption(&p.alpha, "-a", "--alpha",
                   "Faltus (2026) regularization penalization coefficient.");
    args.AddOption(&p.verbosity_level, "-v", "--verbosity",
                   "Solver verbosity level (0 = low, 1 = detailed).");
    args.AddOption(&p.tolerance, "-t", "--tolerance",
                   "Tolerance threshold for iterative linear solvers.");
    args.AddOption(&p.nonlinear_tolerance, "-nt", "--nonlinear-tolerance",
                   "Relative tolerance for the nonlinear Newton solver.");
    args.AddOption(
        &p.variable_gamma, "-vg", "--variable-gamma",
        "Enable dynamic continuation on gamma (0 = off, non-zero = on).");
    args.AddOption(
        &p.variable_tolerance, "-vt", "--variable-tolerance",
        "Enable dynamic continuation on linear tolerance (0 = off).");
    args.AddOption(
        &p.variable_tangent_alpha, "-va", "--variable-alpha",
        "Enable dynamic tangent stiffening on iter 0 (0 = off, non-zero = on).");
    args.AddOption(&p.output_dir, "-d", "--output-dir",
                   "Output directory for ParaView and performance files.");
    args.AddOption(&p.library, "-l", "--library",
                   "Path to the compiled MFront behaviour library.");
    args.AddOption(&p.post_processing, "-pp", "--post-processing",
                   "Enable ParaView/post-processing output (0 = off, 1 = on).");
    args.AddOption(&p.po_string, "-po", "--prediction-operator",
                   "Prediction operator at start of step: ELASTIC, SECANT, "
                   "TANGENT, LAST_ITERATE_OPERATOR.");
    args.Parse();

    if (args.Help()) {
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        args.PrintUsage(std::cout);
      }
      mfem_mgis::finalize();
      std::exit(EXIT_SUCCESS);
    }
    if (!args.Good()) {
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        args.PrintUsage(std::cout);
      }
      mfem_mgis::abort(EXIT_FAILURE);
    }

    if (!p.output_dir.empty() && p.output_dir.back() != '/') {
      p.output_dir += '/';
    }
    if (!p.output_dir.empty()) {
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::filesystem::create_directories(p.output_dir);
      }
#ifdef MFEM_USE_MPI
      MPI_Barrier(MPI_COMM_WORLD);
#endif
    }

    set_prediction_operator(p);
    return args;
  }

  std::ostream& operator<<(std::ostream& os, const TestParameters& p) {
    const int label_width = 36;
    os << "=================================================================="
          "====\n"
       << "                           Test Parameters                        "
          "    \n"
       << "=================================================================="
          "====\n"
       << std::left << std::setw(label_width) << "Mesh file (-m):" << p.mesh_file
       << "\n"
       << std::setw(label_width) << "Library (-l):" << p.library << "\n"
       << std::setw(label_width) << "Finite element order (-o):" << p.order
       << "\n"
       << std::setw(label_width) << "Mesh refinement (-r):" << p.refinement
       << "\n";
    if (p.nbsteps > 0) {
      os << std::setw(label_width) << "Number of time steps (-ns):" << p.nbsteps
         << "\n";
    }
    os << std::setw(label_width) << "Solver (-s):" << p.solver << " ("
       << (p.solver_name ? p.solver_name : "none") << ")\n"
       << std::setw(label_width) << "Preconditioner (-p):" << p.preconditioner
       << " (" << (!p.preconditioner_name.empty() ? p.preconditioner_name : "none")
       << ")\n"
       << std::setw(label_width) << "KDim (-k):" << p.k_dim << "\n"
       << std::setw(label_width)
       << "ILULevelOfFill (-ilu):" << p.ilu_level_of_fill << "\n"
       << std::setw(label_width)
       << "StrongThreshold (-st):" << p.strong_threshold << "\n"
       << std::setw(label_width)
       << "Linear iterations (-i):" << p.linear_iterations << "\n"
       << std::setw(label_width)
       << "Newton iterations (-n):" << p.newton_iterations << "\n"
       << std::setw(label_width)
       << "Linear solver tolerance (-t):" << p.tolerance << "\n"
       << std::setw(label_width)
       << "Nonlinear tolerance (-nt):" << p.nonlinear_tolerance << "\n"
       << std::setw(label_width) << "Gamma (-g):" << p.gamma << "\n"
       << std::setw(label_width) << "Alpha (-a):" << p.alpha << "\n"
       << std::setw(label_width)
       << "Parallel execution:" << (p.parallel ? "true" : "false") << "\n"
       << std::setw(label_width)
       << "Post-processing (-pp):" << p.post_processing
       << (p.post_processing != 0 ? " (enabled)" : " (disabled)") << "\n"
       << std::setw(label_width) << "Verbosity level (-v):" << p.verbosity_level
       << "\n"
       << std::setw(label_width) << "Variable gamma (-vg):"
       << (p.variable_gamma ? "enabled" : "disabled") << "\n"
       << std::setw(label_width) << "Variable tangent alpha (-va):"
       << (p.variable_tangent_alpha ? "enabled" : "disabled") << "\n"
       << std::setw(label_width) << "Variable tolerance (-vt):"
       << (p.variable_tolerance ? "enabled" : "disabled") << "\n"
       << std::setw(label_width) << "Output directory (-d):" << p.output_dir
       << "\n"
       << std::setw(label_width) << "Prediction operator (-po):" << p.po_string
       << "\n"
       << "=================================================================="
          "====\n";
    return os;
  }

  void set_prediction_operator(TestParameters& p) {
    static const std::map<std::string, mfem_mgis::PredictionOperator> po_map = {
        {"LAST_ITERATE_OPERATOR",
         mfem_mgis::PredictionOperator::LAST_ITERATE_OPERATOR},
        {"ELASTIC", mfem_mgis::PredictionOperator::ELASTIC},
        {"TANGENT", mfem_mgis::PredictionOperator::TANGENT},
        {"SECANT", mfem_mgis::PredictionOperator::SECANT},
    };
    const auto it = po_map.find(p.po_string);
    if (it == po_map.end()) {
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::cerr << "Error: unknown prediction operator '" << p.po_string
                  << "'. Expected one of: ELASTIC, SECANT, TANGENT, "
                     "LAST_ITERATE_OPERATOR.\n";
      }
      mfem_mgis::abort(EXIT_FAILURE);
    }
    p.prediction_operator = it->second;
  }

  mfem_mgis::Parameters set_solver_parameters(TestParameters& p) {
    mfem_mgis::Parameters solverParameters{};
    if (!p.parallel) {
      p.solver_name = "UMFPackSolver";
      p.linear_iterations = 0;
      p.preconditioner = -1;
      return solverParameters;
    }

    if (p.solver != 0) {
      solverParameters.insert(mfem_mgis::may_throw, "VerbosityLevel",
                              p.verbosity_level);
    }

    struct SolverSpec {
      const char* name;
      int default_iterations;
      bool is_hypre;
      bool uses_kdim;
    };
    static constexpr SolverSpec kSolvers[] = {
        {"MUMPSSolver", 0, false, false},      // 0
        {"CGSolver", 5000, false, false},      // 1
        {"GMRESSolver", 5000, false, true},    // 2
        {"BiCGSTABSolver", 1000, false, false},  // 3
        {"MINRESSolver", 5000, false, false},  // 4
        {"SLISolver", 1000, false, false},     // 5
        {"HyprePCG", 5000, true, false},       // 6
        {"HypreGMRES", 5000, true, true},      // 7
        {"HypreFGMRES", 5000, true, true},     // 8
    };

    if (p.solver < 0 || p.solver > 8) {
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::cerr << "Provided linear solver option (" << p.solver
                  << ") not recognised.\n";
      }
      mfem_mgis::abort(EXIT_FAILURE);
    }

    if (p.solver == 0) {
#if defined(MFEM_USE_MUMPS)
      p.solver_name = "MUMPSSolver";
      p.linear_iterations = 0;
      p.preconditioner = -1;
      return solverParameters;
#else
      if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
        std::cerr << "Error: MUMPSSolver requested but MFEM is not built "
                     "with MUMPS.\n";
      }
      mfem_mgis::abort(EXIT_FAILURE);
#endif
    }

    const auto& spec = kSolvers[p.solver];
    p.solver_name = spec.name;
    if (p.linear_iterations <= 0) {
      p.linear_iterations = spec.default_iterations;
    }
    solverParameters.insert(mfem_mgis::may_throw, "MaximumNumberOfIterations",
                            p.linear_iterations);
    if (spec.is_hypre) {
      solverParameters.insert(mfem_mgis::may_throw, "Tolerance", p.tolerance);
    } else {
      solverParameters.insert(mfem_mgis::may_throw, "RelativeTolerance",
                              p.tolerance);
      solverParameters.insert(mfem_mgis::may_throw, "AbsoluteTolerance", 0.0);
    }
    if (spec.uses_kdim) {
      solverParameters.insert(mfem_mgis::may_throw, "KDim", p.k_dim);
    }

    return solverParameters;
  }

  mfem_mgis::Parameters set_preconditioner_parameters(TestParameters& p) {
    mfem_mgis::Parameters prec{};
    if (!p.parallel) {
      return prec;
    }

    if (p.preconditioner == -1) {
      p.preconditioner_name = "";
      return prec;
    }

    mfem_mgis::Parameters options{{"VerbosityLevel", p.verbosity_level}};
    switch (p.preconditioner) {
      case 0:
        p.preconditioner_name = "HypreBoomerAMG";
        options.insert(mfem_mgis::may_throw, "Strategy", "Elasticity");
        options.insert(mfem_mgis::may_throw, "StrongThreshold",
                       p.strong_threshold);
        break;
      case 1:
        p.preconditioner_name = "HypreEuclid";
        break;
      case 2:
        p.preconditioner_name = "HypreILU";
        options.insert(mfem_mgis::may_throw, "HypreILULevelOfFill",
                       p.ilu_level_of_fill);
        break;
      case 3:
        p.preconditioner_name = "HypreParaSails";
        break;
      case 4:
        p.preconditioner_name = "HypreDiagScale";
        break;
      default:
        if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
          std::cerr << "Provided preconditioner option (" << p.preconditioner
                    << ") not recognised.\n";
        }
        mfem_mgis::abort(EXIT_FAILURE);
    }

    prec.insert(mfem_mgis::may_throw, "Name", p.preconditioner_name);
    prec.insert(mfem_mgis::may_throw, "Options", options);
    return prec;
  }

  mfem_mgis::Parameters make_faltus_parameters(mfem_mgis::real alpha) {
    return mfem_mgis::Parameters{
        {"Regularization",
         mfem_mgis::Parameters{
             {"Faltus2026",
              mfem_mgis::Parameters{{"PenalizationCoefficient", alpha}}}}}};
  }

  void set_third_medium_properties(
      mfem_mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& mechanics,
      std::initializer_list<const char*> materials,
      mfem_mgis::real bulk_modulus,
      mfem_mgis::real shear_modulus) {
    auto or_die = ctx.getFatalFailureHandler();
    for (const auto* n : materials) {
      auto& m = mechanics.getMaterial(ctx, n, 0) | or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s0, "BulkModulus",
                                           bulk_modulus) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s1, "BulkModulus",
                                           bulk_modulus) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s0, "ShearModulus",
                                           shear_modulus) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s1, "ShearModulus",
                                           shear_modulus) |
          or_die;
    }
  }

  void set_elastic_properties(mfem_mgis::Context& ctx,
                              mfem_mgis::NonLinearEvolutionProblem& mechanics,
                              std::initializer_list<const char*> materials,
                              mfem_mgis::real young_modulus,
                              mfem_mgis::real poisson_ratio) {
    auto or_die = ctx.getFatalFailureHandler();
    for (const auto* n : materials) {
      auto& m = mechanics.getMaterial(ctx, n, 0) | or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s0, "YoungModulus",
                                           young_modulus) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s1, "YoungModulus",
                                           young_modulus) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s0, "PoissonRatio",
                                           poisson_ratio) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s1, "PoissonRatio",
                                           poisson_ratio) |
          or_die;
    }
  }

  mfem_mgis::Parameters configure_solvers(
      mfem_mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& mechanics,
      TestParameters& p) {
    auto or_die = ctx.getFatalFailureHandler();

    mechanics.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION,
         .prediction_operator = p.prediction_operator});

    mechanics.setSolverParameters(
        ctx, {{"VerbosityLevel", p.verbosity_level},
              {"RelativeTolerance", p.nonlinear_tolerance},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", p.newton_iterations}}) |
        or_die;

    auto solverParameters = set_solver_parameters(p);
    auto prec = set_preconditioner_parameters(p);

    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      std::cout << p << '\n';
    }

    if (p.parallel) {
      if (p.preconditioner != -1 && p.solver != 0) {
        solverParameters.insert(mfem_mgis::may_throw,
                                mfem_mgis::Parameters{{"Preconditioner", prec}});
      }
      mechanics.setLinearSolver(ctx, p.solver_name, solverParameters) | or_die;
    } else {
      mechanics.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    }

    return solverParameters;
  }

  void check_and_save_convergence_info(mfem_mgis::SimulationOutput& out_params,
                                       mfem_mgis::ExitStatus exit_status,
                                       const std::string& output_dir) {
    if (!mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      return;
    }

    std::cout << "--- Exit status : "
              << ((mfem_mgis::ExitStatus::success == exit_status)
                      ? "success"
                      : ((mfem_mgis::ExitStatus::unrecoverableError ==
                          exit_status)
                             ? "unrecoverable error"
                             : "recoverable error"))
              << "\n";

    if (!output_dir.empty()) {
      std::filesystem::create_directories(output_dir);
    }

    const std::string filepath = output_dir + "iteration_metrics.csv";
    std::ofstream csv_file(filepath);
    if (!csv_file.is_open()) {
      throw std::runtime_error("Failed to open file for writing: " + filepath);
    }

    csv_file << "step_id,time_begin,time_end,dt,substep_level,"
                "step_non_lin_iter,non_lin_iter,lin_sol_iter,"
                "initial_res,final_res,lambda_min,lambda_max,cond_number\n";

    auto step_outputs = mfem_mgis::get<std::vector<mfem_mgis::Parameter>>(
        mfem_mgis::may_throw, out_params, "TimeStepOutputs");
    auto number_of_timesteps = mfem_mgis::get<mfem_mgis::size_type>(
        mfem_mgis::may_throw, out_params, "NumberOfTimeSteps");
    auto number_of_substeps = mfem_mgis::get<mfem_mgis::size_type>(
        mfem_mgis::may_throw, out_params, "NumberOfSubSteps");

    mfem_mgis::real max_dt = 0.0;
    for (const auto& step_param : step_outputs) {
      auto step = mfem_mgis::get<mfem_mgis::Parameters>(mfem_mgis::may_throw,
                                                        step_param);
      const auto begin_t = mfem_mgis::get<mfem_mgis::real>(
          mfem_mgis::may_throw,
          mfem_mgis::get(mfem_mgis::may_throw, step, "BeginningOfTimeStep"));
      const auto end_t = mfem_mgis::get<mfem_mgis::real>(
          mfem_mgis::may_throw,
          mfem_mgis::get(mfem_mgis::may_throw, step, "EndOfTimeStep"));
      max_dt = std::max(max_dt, end_t - begin_t);
    }

    mfem_mgis::size_type max_non_lin_iter = 0;
    mfem_mgis::size_type total_non_lin_iter = 0;
    mfem_mgis::size_type total_lin_sol_iter = 0;
    mfem_mgis::size_type step_id = 0;

    for (const auto& step_param : step_outputs) {
      auto step = mfem_mgis::get<mfem_mgis::Parameters>(mfem_mgis::may_throw,
                                                        step_param);
      auto next_state = mfem_mgis::get<mfem_mgis::Parameters>(
          mfem_mgis::may_throw, step, "ComputeNextStateOutput");
      auto solver = mfem_mgis::get<mfem_mgis::Parameters>(mfem_mgis::may_throw,
                                                          next_state, "Solver");

      const auto iterations = mfem_mgis::get<mfem_mgis::size_type>(
          mfem_mgis::may_throw, solver, "NumberOfIterations");
      max_non_lin_iter = std::max(max_non_lin_iter, iterations);
      total_non_lin_iter += iterations;

      const auto initial_res = mfem_mgis::get<mfem_mgis::real>(
          mfem_mgis::may_throw, solver, "InitialResidualNorm");
      const auto final_res = mfem_mgis::get<mfem_mgis::real>(
          mfem_mgis::may_throw, solver, "FinalResidualNorm");
      const auto begin_time_step = mfem_mgis::get<mfem_mgis::real>(
          mfem_mgis::may_throw,
          mfem_mgis::get(mfem_mgis::may_throw, step, "BeginningOfTimeStep"));
      const auto end_time_step = mfem_mgis::get<mfem_mgis::real>(
          mfem_mgis::may_throw,
          mfem_mgis::get(mfem_mgis::may_throw, step, "EndOfTimeStep"));
      const mfem_mgis::real dt = end_time_step - begin_time_step;

      int substep_level = 0;
      if (max_dt > 0.0 && dt > 0.0 && dt < max_dt * (1.0 - 1e-6)) {
        substep_level = std::max(
            0, static_cast<int>(std::llround(std::log2(max_dt / dt))));
      }

      std::cout << "While computing " << begin_time_step << " to "
                << end_time_step << " (dt=" << dt
                << ", substep_level=" << substep_level << ") :\n\t"
                << "Iterations: " << iterations
                << " | Initial Residual: " << initial_res
                << " | Final Residual: " << final_res << "\n";

      bool wrote_linear_rows = false;
      if (mfem_mgis::contains(solver, "Iterations")) {
        const auto iteration_information =
            mfem_mgis::get<std::vector<mfem_mgis::Parameter>>(
                mfem_mgis::may_throw, solver, "Iterations");
        int non_lin_index = 1;
        for (const auto& iter : iteration_information) {
          auto information = mfem_mgis::get<mfem_mgis::Parameters>(
              mfem_mgis::may_throw, iter);
          if (!mfem_mgis::contains(information, "LinearSolver")) {
            ++non_lin_index;
            continue;
          }
          auto linear_solver = mfem_mgis::get<mfem_mgis::Parameters>(
              mfem_mgis::may_throw, information, "LinearSolver");
          const auto lin_sol_iter = mfem_mgis::get<mfem_mgis::size_type>(
              mfem_mgis::may_throw, linear_solver, "NumberOfIterations");

          const double nan = std::numeric_limits<double>::quiet_NaN();
          double lmin = nan;
          double lmax = nan;
          double kappa = nan;
          if (mfem_mgis::contains(linear_solver, "ConditionNumber")) {
            lmin = mfem_mgis::get<mfem_mgis::real>(
                mfem_mgis::may_throw, linear_solver, "LambdaMin");
            lmax = mfem_mgis::get<mfem_mgis::real>(
                mfem_mgis::may_throw, linear_solver, "LambdaMax");
            kappa = mfem_mgis::get<mfem_mgis::real>(
                mfem_mgis::may_throw, linear_solver, "ConditionNumber");
          }

          csv_file << step_id << "," << begin_time_step << "," << end_time_step
                   << "," << dt << "," << substep_level << "," << iterations
                   << "," << non_lin_index << "," << lin_sol_iter << ","
                   << initial_res << "," << final_res << "," << lmin << ","
                   << lmax << "," << kappa << "\n";

          std::cout << "\tFor non-lin iteration " << non_lin_index
                    << " linear solver had " << lin_sol_iter << " iterations";
          if (!std::isnan(kappa)) {
            std::cout << ", kappa(M^-1 A) ~ " << kappa;
          }
          std::cout << ".\n";

          ++non_lin_index;
          total_lin_sol_iter += lin_sol_iter;
          wrote_linear_rows = true;
        }
      }

      if (!wrote_linear_rows) {
        csv_file << step_id << "," << begin_time_step << "," << end_time_step
                 << "," << dt << "," << substep_level << "," << iterations
                 << "," << iterations << "," << 0 << "," << initial_res << ","
                 << final_res << ",nan,nan,nan\n";
      }

      ++step_id;
    }

    std::cout << "Summary : NumberOfTimeSteps = " << number_of_timesteps
              << " | NumberOfSubSteps = " << number_of_substeps
              << " | Converged steps recorded = " << step_outputs.size()
              << " | Total Newton iterations = " << total_non_lin_iter
              << " | Max Newton iterations/step = " << max_non_lin_iter
              << " | Total linear solver iterations = " << total_lin_sol_iter
              << "\n";
  }

  int finalize_simulation(
      mfem_mgis::Context& ctx,
      const TestParameters& p,
      mfem_mgis::ExitStatus exit_status,
      std::optional<mfem_mgis::SimulationOutput>& sim_output) {
    const bool ok = (exit_status == mfem_mgis::ExitStatus::success);
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      std::cout << "Exit status : " << (ok ? "Success\n" : "Failed\n");

      std::ofstream status(p.output_dir + "run.status");
      status << (ok ? "SUCCESS\n" : "FAILED\n");

      if (sim_output.has_value()) {
        check_and_save_convergence_info(sim_output.value(), exit_status,
                                        p.output_dir);
      } else {
        std::cout << "No simulation output recorded (step failed).\n";
      }
    }

    print_memory_footprint("After Solving:");
    mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
    mfem_mgis::Profiler::OutputManager::writeFile(
        ctx, p.output_dir + mfem_mgis::Profiler::OutputManager::build_name());
    std::cout << std::flush;
    std::cerr << std::flush;
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
  }

}  // namespace thirdmedium_utils
