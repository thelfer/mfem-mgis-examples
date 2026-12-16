/*!
 * \file   CShapeContact.cxx
 * \brief  2D plane-strain third-medium self-contact benchmark on a C-shaped
 *         domain.
 */

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "ThirdMediumUtils.hxx"

int main(int argc, char** argv) {
  constexpr const auto dim = mfem_mgis::size_type{2};
  constexpr auto default_nsteps = mfem_mgis::size_type{100};
  constexpr auto H_disp = mfem_mgis::real{0.85};  // Total downward displacement
  constexpr auto te = mfem_mgis::real{1};
  constexpr auto Ks = mfem_mgis::real{200e9};
  constexpr auto Gs = mfem_mgis::real{200e9};
  constexpr auto E = mfem_mgis::real{210e9};
  constexpr auto nu = mfem_mgis::real{0.3};

  mfem_mgis::initialize(argc, argv);

  thirdmedium_utils::TestParameters p;
  p.mesh_file = "point_load_approx_full.msh";
  auto args = thirdmedium_utils::parse_options(p, argc, argv);
  const auto nsteps = (p.nbsteps > 0) ? p.nbsteps : default_nsteps;

  if (mfem_mgis::isMPIMainProcessForDefaultCommunicator()) {
    args.PrintOptions(std::cout);
    std::cout << "Parallel : " << p.parallel << '\n';
  }

  auto ctx = mfem_mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  ctx.enableProfiling(true);

  const char* behaviour1 = "Elasticity";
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
              {"Hypothesis", "PlaneStrain"},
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
  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "SOLID", p.library,
                                   behaviour1) |
      or_die;

  thirdmedium_utils::set_third_medium_properties(ctx, mechanics, {"VOID"},
                                                 factor * Ks, factor * Gs);
  thirdmedium_utils::set_elastic_properties(ctx, mechanics, {"SOLID"}, E, nu);

  // Boundary conditions
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "LEFT_WALL"}, {"Component", 0}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "LEFT_WALL"}, {"Component", 1}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx,
      {{"Boundary", "GAMMA_D"},
       {"Component", 1},
       {"LoadingEvolution",
        [H_disp, te](const auto t) { return -H_disp * (t / te); }}}) |
      or_die;

  auto solverParameters =
      thirdmedium_utils::configure_solvers(ctx, mechanics, p);

  if (p.post_processing) {
    mechanics.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", p.output_dir + "displacements"}}) |
        or_die;
    auto results =
        std::vector<mfem_mgis::Parameter>{"StressExport", "JacobiExport"};
    auto third_medium_materials = std::vector<mfem_mgis::Parameter>{"VOID"};
    mechanics.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", p.output_dir + "ResultsAtNodes"},
         {"Materials", third_medium_materials},
         {"Results", results}}) |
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
