/*!
 * \file   BendingTest3D.cxx
 * \brief  3D third-medium contact benchmark: beam bending between two bodies.
 * \author Thomas Helfer, Guillaume Latu, Nicolas Ségala
 * \date   06/04/2021
 */

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "ThirdMediumUtils.hxx"

int main(int argc, char** argv) {
  constexpr const auto dim = mfem_mgis::size_type{3};
  constexpr auto default_nsteps = mfem_mgis::size_type{50};
  constexpr auto H = mfem_mgis::real{0.6};
  constexpr auto te = mfem_mgis::real{1};
  constexpr auto Ks = mfem_mgis::real{200e9};
  constexpr auto Gs = mfem_mgis::real{200e9};
  constexpr auto E = mfem_mgis::real{210e9};
  constexpr auto nu = mfem_mgis::real{0.3};

  mfem_mgis::initialize(argc, argv);

  thirdmedium_utils::TestParameters p;
  p.mesh_file = "bending3D_thin.msh";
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

  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "VOID1_3D", p.library,
                                   behaviour2, faltus_parameters) |
      or_die;
  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "VOID2_3D", p.library,
                                   behaviour2, faltus_parameters) |
      or_die;
  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "POUTRE_3D", p.library,
                                   behaviour1) |
      or_die;

  thirdmedium_utils::set_third_medium_properties(
      ctx, mechanics, {"VOID1_3D", "VOID2_3D"}, factor * Ks, factor * Gs);
  thirdmedium_utils::set_elastic_properties(ctx, mechanics, {"POUTRE_3D"}, E,
                                            nu);

  // X-axis and Y-axis constraints
  for (const auto& n : {"LPOUG", "LVOI1G", "LVOI1D", "LBOD1D"}) {
    mechanics.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", n}, {"Component", 0}}) |
        or_die;
  }
  mechanics.addUniformDirichletBoundaryCondition(
      ctx,
      {{"Boundary", "LBOD1D"},
       {"Component", 1},
       {"LoadingEvolution",
        [H, te](const auto t) { return -H * (t / te); }}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "LBOD2H"}, {"Component", 0}}) |
      or_die;
  mechanics.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", "LBOD2H"}, {"Component", 1}}) |
      or_die;

  // Out-of-plane Z constraints for plane-strain-like extrusion
  for (const auto& n : {"Z_BACK_FACE", "Z_FRONT_FACE"}) {
    mechanics.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", n}, {"Component", 2}}) |
        or_die;
  }

  auto solverParameters =
      thirdmedium_utils::configure_solvers(ctx, mechanics, p);

  // Always record the resultant force on LBOD1D at every time step for
  // quantitative solver/campaign comparisons.
  mechanics.addPostProcessing(
      ctx, "ComputeResultantForceOnBoundary",
      {{"Boundary", "LBOD1D"},
       {"OutputFileName", p.output_dir + "force_boundary.txt"}}) |
      or_die;

  auto register_paraview_exports = [&]() {
    mechanics.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", p.output_dir + "displacements3D"}}) |
        or_die;
    auto results =
        std::vector<mfem_mgis::Parameter>{"StressExport", "JacobiExport"};
    auto third_medium_materials =
        std::vector<mfem_mgis::Parameter>{"VOID1_3D", "VOID2_3D"};
    mechanics.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", p.output_dir + "ResultsAtNodes"},
         {"Materials", third_medium_materials},
         {"Results", results}}) |
        or_die;
  };

  // -pp 1 exports every step; -pp 2 exports only the final converged state
  if (p.post_processing == 1) {
    register_paraview_exports();
  }

  thirdmedium_utils::setup_additional_convergence_criteria(
      mechanics, ctx, p, solverParameters, factor * Ks, factor * Gs,
      {"VOID1_3D", "VOID2_3D"});

  const auto t_end = (p.end_time > 0) ? mfem_mgis::real{p.end_time} : te;
  auto [exit_status, sim_output] =
      thirdmedium_utils::run_solve(ctx, mechanics, 0, t_end, nsteps);

  if (p.post_processing > 1 &&
      exit_status == mfem_mgis::ExitStatus::success) {
    register_paraview_exports();
    mechanics.executePostProcessings(ctx, te, 0) | or_die;
  }

  return thirdmedium_utils::finalize_simulation(ctx, p, exit_status,
                                                sim_output);
}
