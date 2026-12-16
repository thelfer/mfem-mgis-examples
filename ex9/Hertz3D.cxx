/*!
 * \file   Hertz3D.cxx
 * \brief  3D Hertz contact validation benchmark (sphere on flat quarter model).
 */

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "ThirdMediumUtils.hxx"

int main(int argc, char** argv) {
  constexpr const auto dim = mfem_mgis::size_type{3};
  constexpr auto default_nsteps = mfem_mgis::size_type{50};
  constexpr auto H = mfem_mgis::real{0.05};  // Applied Y-displacement
  constexpr auto te = mfem_mgis::real{1.0};
  constexpr auto Ks = mfem_mgis::real{200e9};
  constexpr auto Gs = mfem_mgis::real{200e9};
  // Elastic constants of the two solids (read by validation scripts: keep the
  // names E_foundation / nu_foundation / E_indenter / nu_indenter).
  constexpr auto E_foundation = mfem_mgis::real{210e9};
  constexpr auto nu_foundation = mfem_mgis::real{0.3};
  constexpr auto E_indenter = mfem_mgis::real{2100e9};  // 10x stiffer
  constexpr auto nu_indenter = mfem_mgis::real{0.3};

  mfem_mgis::initialize(argc, argv);

  thirdmedium_utils::TestParameters p;
  p.mesh_file = "hertz3D_test.msh";
  auto args = thirdmedium_utils::parse_options(p, argc, argv);
  const auto nsteps = (p.nbsteps > 0) ? p.nbsteps : default_nsteps;

  if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
    args.PrintOptions(std::cout);
  }

  auto ctx = mfem_mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  ctx.enableProfiling(true);

  const char* behaviour1 = "ElasticityHertz";
  const char* behaviour2 = "ThirdMediumContactHyperElasticBehaviour";
  constexpr bool parallel = thirdmedium_utils::kDefaultParallel;

  auto mechanics =
      mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
          ctx,
          mfem_mgis::dict{
              {"MeshFileName", p.mesh_file},
              {"FiniteElementFamily", "H1"},
              {"FiniteElementOrder", p.order},
              {"UnknownsSize", dim},
              {"FiniteElementSpaceOrdering", "byVDIM"},
              {"NumberOfUniformRefinements", p.parallel ? p.refinement : 0},
              {"Hypothesis", "Tridimensional"},
              {"Parallel", p.parallel}}) |
      or_die;

  thirdmedium_utils::print_mesh_information(
      mechanics.getImplementation<parallel>());
  thirdmedium_utils::print_memory_footprint("After_problem:");
  thirdmedium_utils::save_unknowns_info(mechanics.getImplementation<parallel>(),
                                        p.output_dir);

  const auto factor = mfem_mgis::real{p.gamma};
  const auto faltus_parameters =
      thirdmedium_utils::make_faltus_parameters(p.alpha);

  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "VOID", p.library,
                                   behaviour2, faltus_parameters) |
      or_die;
  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "FOUNDATION", p.library,
                                   behaviour1) |
      or_die;
  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "INDENTER", p.library,
                                   behaviour1) |
      or_die;

  thirdmedium_utils::set_third_medium_properties(ctx, mechanics, {"VOID"},
                                                 factor * Ks, factor * Gs);
  thirdmedium_utils::set_elastic_properties(ctx, mechanics, {"FOUNDATION"},
                                            E_foundation, nu_foundation);
  thirdmedium_utils::set_elastic_properties(ctx, mechanics, {"INDENTER"},
                                            E_indenter, nu_indenter);

  // Boundary conditions
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "FOUND_BOT"}, {"Component", 0}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "FOUND_BOT"}, {"Component", 1}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "SYM_FOUND_X"}, {"Component", 0}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "SYM_IND_X"}, {"Component", 0}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "SYM_FOUND_Z"}, {"Component", 2}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "SYM_IND_Z"}, {"Component", 2}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "SYM_VOID_X"}, {"Component", 0}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "SYM_VOID_Z"}, {"Component", 2}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx,
      {{"Boundary", "IND_TOP"},
       {"Component", 1},
       {"LoadingEvolution",
        [H, te](const auto t) { return -H * (t / te); }}}) |
      or_die;

  auto solverParameters =
      thirdmedium_utils::configure_solvers(ctx, mechanics, p);

  if (p.post_processing) {
    mechanics.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", p.output_dir + "hertz3D_disp"}}) |
        or_die;

    auto results =
        std::vector<mfem_mgis::Parameter>{"StressExport", "JacobiExport"};
    auto exported_materials = std::vector<mfem_mgis::Parameter>{"VOID"};
    mechanics.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", p.output_dir + "ResultsAtNodesVoid"},
         {"Materials", exported_materials},
         {"Results", results}}) |
        or_die;

    auto results_yy = std::vector<mfem_mgis::Parameter>{"StressYY"};
    auto solid_materials =
        std::vector<mfem_mgis::Parameter>{"INDENTER", "FOUNDATION"};
    mechanics.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", p.output_dir + "ResultsAtNodes"},
         {"Materials", solid_materials},
         {"Results", results_yy}}) |
        or_die;

    mechanics.addPostProcessing(
        ctx, "MeanThermodynamicForces",
        {{"OutputFileName", p.output_dir + "avgStress"}}) |
        or_die;
    mechanics.addPostProcessing(
        ctx, "ComputeResultantForceOnBoundary",
        {{"Boundary", "IND_TOP"},
         {"OutputFileName", p.output_dir + "force_top.txt"}}) |
        or_die;
    mechanics.addPostProcessing(
        ctx, "ComputeResultantForceOnBoundary",
        {{"Boundary", "FOUND_BOT"},
         {"OutputFileName", p.output_dir + "force_bot.txt"}}) |
        or_die;
  }

  thirdmedium_utils::setup_additional_convergence_criteria(
      mechanics, ctx, p, solverParameters, factor * Ks, factor * Gs, {"VOID"});

  const auto t_end = (p.end_time > 0) ? mfem_mgis::real{p.end_time} : te;
  auto [exit_status, sim_output] =
      thirdmedium_utils::run_solve(ctx, mechanics, 0, t_end, nsteps);

  return thirdmedium_utils::finalize_simulation(ctx, p, exit_status,
                                                sim_output);
}
