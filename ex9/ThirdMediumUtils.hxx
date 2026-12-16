#pragma once

#include <array>
#include <cstdlib>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Simulation.hxx"

namespace thirdmedium_utils {

#if defined(MFEM_USE_MUMPS) && defined(MFEM_USE_MPI)
  inline constexpr bool kDefaultParallel = true;
#else
  inline constexpr bool kDefaultParallel = false;
#endif

  struct TestParameters {
    std::string mesh_file = "third_medium.msh";
    std::string library = "src/libBehaviour.so";
    int solver = 0;  // Default: MUMPSSolver
    const char* solver_name = "MUMPSSolver";
    int preconditioner = -1;  // Default: no preconditioner
    std::string preconditioner_name = "";
    int k_dim = 200;
    int ilu_level_of_fill = 1;
    double strong_threshold = 0.25;
    int newton_iterations = 100;
    int linear_iterations = -1;  // < 0 selects solver-specific default
    double tolerance = 1e-12;
    double nonlinear_tolerance = 1e-6;
    double gamma = 5e-7;
    double alpha = 1e11;
    int order = 1;
    bool parallel = kDefaultParallel;
    int refinement = 0;
    int nbsteps = -1;
    double end_time = -1.0;            // < 0 keeps test-case default
    int post_processing = 0;     // 0: disabled, non-zero: enabled
    int verbosity_level = 0;     // 0: low, 1: detailed
    int variable_gamma = 0;      // 0: disabled, non-zero: enabled
    int variable_tolerance = 0;  // 0: disabled, non-zero: enabled
    int variable_tangent_alpha = 0;  // 0: disabled, non-zero: enabled
    std::string output_dir = "output/";
    std::string po_string = "ELASTIC";
    mfem_mgis::PredictionOperator prediction_operator =
        mfem_mgis::PredictionOperator::ELASTIC;
  };

  void setup_additional_convergence_criteria(
      mfem_mgis::NonLinearEvolutionProblem& mechanics,
      mfem_mgis::Context& ctx,
      TestParameters& p,
      mfem_mgis::Parameters& solver_parameters,
      double bulk_modulus,
      double shear_modulus,
      std::vector<std::string> materials);

  std::array<long, 3> get_memory_checkpoint();
  void print_memory_footprint(const std::string& msg);

  mfem::OptionsParser parse_options(TestParameters& p, int argc, char** argv);
  void set_prediction_operator(TestParameters& p);
  mfem_mgis::Parameters set_solver_parameters(TestParameters& p);
  mfem_mgis::Parameters set_preconditioner_parameters(TestParameters& p);
  std::ostream& operator<<(std::ostream& os, const TestParameters& p);

  mfem_mgis::Parameters make_faltus_parameters(mfem_mgis::real alpha);

  void set_third_medium_properties(
      mfem_mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& mechanics,
      std::initializer_list<const char*> materials,
      mfem_mgis::real bulk_modulus,
      mfem_mgis::real shear_modulus);

  void set_elastic_properties(mfem_mgis::Context& ctx,
                              mfem_mgis::NonLinearEvolutionProblem& mechanics,
                              std::initializer_list<const char*> materials,
                              mfem_mgis::real young_modulus,
                              mfem_mgis::real poisson_ratio);

  mfem_mgis::Parameters configure_solvers(
      mfem_mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& mechanics,
      TestParameters& p);

  void check_and_save_convergence_info(mfem_mgis::SimulationOutput& out_params,
                                       mfem_mgis::ExitStatus exit_status,
                                       const std::string& output_dir);

  int finalize_simulation(
      mfem_mgis::Context& ctx,
      const TestParameters& p,
      mfem_mgis::ExitStatus exit_status,
      std::optional<mfem_mgis::SimulationOutput>& sim_output);

  template <typename Implementation>
  void print_mesh_information(Implementation& impl) {
    using mfem_mgis::Profiler::Utils::Message;
    using mfem_mgis::Profiler::Utils::sum;
    Message("INFO: print_mesh_information");
    auto* mesh = impl.getFiniteElementSpace().GetMesh();
    const int64_t numbers_of_vertices =
        sum(static_cast<int64_t>(mesh->GetNV()));
    const int64_t numbers_of_elements =
        sum(static_cast<int64_t>(mesh->GetNE()));
    const double h = (mesh->GetNE() > 0) ? mesh->GetElementSize(0) : 0.0;
    auto& fespace = impl.getFiniteElementSpace();
    const int64_t unknowns = sum(static_cast<int64_t>(fespace.GetTrueVSize()));
    const int64_t unknowns_vsize =
        sum(static_cast<int64_t>(fespace.GetVSize()));

    Message("INFO: number of vertices -> ", numbers_of_vertices);
    Message("INFO: number of elements -> ", numbers_of_elements);
    Message("INFO: element size -> ", h);
    Message("INFO: Number of finite element unknowns (TrueVSize) : ", unknowns,
            " | (VSize) : ", unknowns_vsize);
  }

  template <typename Implementation>
  void save_unknowns_info(Implementation& impl, const std::string& output_dir) {
    using mfem_mgis::Profiler::Utils::sum;
    auto& fespace = impl.getFiniteElementSpace();
    const int64_t unknowns = sum(static_cast<int64_t>(fespace.GetTrueVSize()));

    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
      std::ofstream file(output_dir + "unknowns.status");
      file << unknowns;
    }
  }

  template <typename Problem>
  std::pair<mfem_mgis::ExitStatus, std::optional<mfem_mgis::SimulationOutput>>
  run_solve(mfem_mgis::Context& ctx,
            Problem& mechanics,
            double ts,
            double te,
            int nsteps) {
    CatchTimeSection(ctx, "Solve");
    auto or_die = ctx.getFatalFailureHandler();

    mfem_mgis::Parameters params;
    params.insert(mfem_mgis::may_throw, "KeepOutputs", true);

    std::vector<mfem_mgis::Parameter> times_vec;
    times_vec.reserve(static_cast<std::size_t>(nsteps) + 1);
    const double dt = (te - ts) / nsteps;
    for (int i = 0; i <= nsteps; ++i) {
      times_vec.push_back(ts + i * dt);
    }
    params.insert(mfem_mgis::may_throw, "Times", times_vec);

    auto s =
        mfem_mgis::construct<mfem_mgis::Simulation>(ctx, mechanics, params) |
        or_die;
    const auto run_out = s.run(ctx);
    if (run_out.first.shallStop()) {
      mfem::out << ctx.getErrorMessage() << '\n';
    }
    return run_out;
  }

}  // namespace thirdmedium_utils
