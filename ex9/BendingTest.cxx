/*!
 * \file   BendingTest.cxx
 * \brief  2D plane-strain third-medium contact benchmark: beam bending between
 *         two rigid/curved bodies.
 * \author Thomas Helfer, Guillaume Latu, Nicolas Ségala
 * \date   06/04/2021
 */

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/MechanicalPostProcessings.hxx"
#include "MFEMMGIS/PostProcessing/PointsSetCurvesWriter.hxx"
#include "mfem/fem/datacollection.hpp"

#include "ThirdMediumUtils.hxx"

int main(int argc, char** argv) {
  constexpr const auto dim = mfem_mgis::size_type{2};
  constexpr auto default_nsteps = mfem_mgis::size_type{50};
  constexpr auto H = mfem_mgis::real{0.6};
  constexpr auto te = mfem_mgis::real{1};
  constexpr auto Ks = mfem_mgis::real{200e9};
  constexpr auto Gs = mfem_mgis::real{200e9};
  constexpr auto E = mfem_mgis::real{210e9};
  constexpr auto nu = mfem_mgis::real{0.3};

  mfem_mgis::initialize(argc, argv);

  thirdmedium_utils::TestParameters p;
  p.mesh_file = "bending.msh";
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

  // Line along the bottom surface of the beam for displacement curve extraction
  auto lOA = mfem_mgis::dict{
      {"Line",
       mfem_mgis::dict{
           {"InitialPoint", "O"},
           {"FinalPoint", "A"},
           {"Discretization",
            mfem_mgis::dict{
                {"Uniform", mfem_mgis::dict{{"NumberOfPoints", 20}}}}}}}};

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
              {"Points", mfem_mgis::dict{{"O", mfem_mgis::list{0, 0.55}},
                                         {"A", mfem_mgis::list{2, 0.55}}}},
              {"PointsSets", mfem_mgis::dict{{"lOA", lOA}}},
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

  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "VOID1", p.library,
                                   behaviour2, faltus_parameters) |
      or_die;
  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "VOID2", p.library,
                                   behaviour2, faltus_parameters) |
      or_die;
  mechanics.addBehaviourIntegrator(ctx, "Mechanics", "POUTRE", p.library,
                                   behaviour1) |
      or_die;

  thirdmedium_utils::set_third_medium_properties(
      ctx, mechanics, {"VOID1", "VOID2"}, factor * Ks, factor * Gs);
  thirdmedium_utils::set_elastic_properties(ctx, mechanics, {"POUTRE"}, E, nu);

  // Boundary conditions
  for (const auto& n : {"LPOUG", "LVOI1G", "LBOD1D"}) {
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

  auto solverParameters =
      thirdmedium_utils::configure_solvers(ctx, mechanics, p);

  if (p.post_processing) {
    mechanics.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", p.output_dir + "displacements"}}) |
        or_die;

    auto results =
        std::vector<mfem_mgis::Parameter>{"StressExport", "JacobiExport"};
    auto third_medium_materials =
        std::vector<mfem_mgis::Parameter>{"VOID1", "VOID2"};
    mechanics.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", p.output_dir + "ResultsAtNodes"},
         {"Materials", third_medium_materials},
         {"Results", results}}) |
        or_die;

    mechanics.addPostProcessing(
        ctx, "ComputeResultantForceOnBoundary",
        {{"Boundary", "LPOUV"}, {"OutputFileName", p.output_dir + "force.txt"}}) |
        or_die;

    // Extract displacement profile along the bottom of the beam
    auto fed = mechanics.getFiniteElementDiscretization();
    auto& fes = fed.getFiniteElementSpace<parallel>();
    auto f =
        mfem_mgis::make_shared<mfem_mgis::GridFunction<parallel>>(ctx, &fes);
    f->MakeTRef(&fes, mechanics.getUnknowns(mfem_mgis::ets), 0);
    auto line_curve = mfem_mgis::make_shared<mfem_mgis::PointsSetCurvesWriter>(
                          ctx, fed.getFiniteElementSpacesManager(),
                          mfem_mgis::dict{
                              {"File", p.output_dir + "displacement-bottom.txt"},
                              {"Precision", 14},
                              {"PointsSet", "lOA"},
                              {"ExportCurvilinearAbscissa", true},
                              {"ExportCoordinates", false}}) |
                      or_die;
    line_curve->add(ctx, "Displacement", *f) | or_die;
    line_curve->writeFileHeader(ctx) | or_die;
    mechanics.addPostProcessing(
        ctx, [&ctx, &or_die, line_curve, f](const mfem_mgis::real t,
                                            const mfem_mgis::real dt) {
          f->SetFromTrueVector();
          line_curve->writeValues(ctx, {.begin = t, .end = t + dt, .dt = dt},
                                  mfem_mgis::ets) |
              or_die;
        }) |
        or_die;

    // L2 projection of Cauchy stress and von Mises stress on the beam
    auto& m_beam = mechanics.getMaterial(ctx, "POUTRE", 0) | or_die;
    auto stress = mfem_mgis::make_shared<mfem_mgis::PartialQuadratureFunction>(
                      ctx, m_beam.getPartialQuadratureSpace(), 4) |
                  or_die;
    auto vmises = mfem_mgis::make_shared<mfem_mgis::PartialQuadratureFunction>(
                      ctx, m_beam.getPartialQuadratureSpace(), 1) |
                  or_die;
    auto nodal_stress =
        mfem_mgis::make_shared<mfem_mgis::L2ProjectionResult<parallel>>(
            ctx, mfem_mgis::createL2ProjectionResult<parallel>(ctx, {*stress}) |
                     or_die) |
        or_die;
    auto nodal_vmises =
        mfem_mgis::make_shared<mfem_mgis::L2ProjectionResult<parallel>>(
            ctx, mfem_mgis::createL2ProjectionResult<parallel>(ctx, {*vmises}) |
                     or_die) |
        or_die;
    auto exporter = mfem_mgis::make_shared<mfem::ParaViewDataCollection>(
                        ctx, p.output_dir + "CauchyStress") |
                    or_die;
    exporter->SetDataFormat(mfem::VTKFormat::BINARY);
    if ((nodal_vmises->submesh.get() == nullptr) ||
        (nodal_vmises->submesh.get() != nodal_stress->submesh.get())) {
      mfem_mgis::abort("internal error");
    }
    exporter->SetMesh(nodal_vmises->submesh.get());
    exporter->RegisterField("CauchyStress", nodal_stress->result.get());
    exporter->RegisterField("vonMisesStress", nodal_vmises->result.get());
    mechanics.addPostProcessing(
        ctx,
        [&ctx, &or_die, &mechanics, exporter, vmises, stress, nodal_vmises,
         nodal_stress,
         count = 0](const mfem_mgis::real t, const mfem_mgis::real dt) mutable {
          exporter->SetCycle(count++);
          exporter->SetTime(t + dt);
          const auto& m = mechanics.getMaterial(ctx, "POUTRE", 0) | or_die;
          mfem_mgis::computeCauchyStress(ctx, *stress, m, mfem_mgis::ets) |
              or_die;
          mfem_mgis::computeVonMisesEquivalentStress(ctx, *vmises, m,
                                                     mfem_mgis::ets) |
              or_die;
          auto& lsf = mfem_mgis::LinearSolverFactory<parallel>::getFactory();
          auto& fespace = mechanics.getFiniteElementDiscretization()
                              .getFiniteElementSpace<parallel>();
          auto linear_solver = [&]() {
            if constexpr (parallel) {
              return lsf.generate(ctx, "MUMPSSolver", fespace, {}) | or_die;
            } else {
              return lsf.generate(
                         ctx, "CGSolver", fespace,
                         {{"RelativeTolerance", 1e-12},
                          {"AbsoluteTolerance", 0.},
                          {"MaximumNumberOfIterations", 1000}}) |
                     or_die;
            }
          }();
          mfem_mgis::updateL2Projection(ctx, *nodal_stress, linear_solver,
                                        {*stress}) |
              or_die;
          mfem_mgis::updateL2Projection(ctx, *nodal_vmises, linear_solver,
                                        {*vmises}) |
              or_die;
          exporter->Save();
        }) |
        or_die;
  }

  thirdmedium_utils::setup_additional_convergence_criteria(
      mechanics, ctx, p, solverParameters, factor * Ks, factor * Gs,
      {"VOID1", "VOID2"});

  const auto t_end = (p.end_time > 0) ? mfem_mgis::real{p.end_time} : te;
  auto [exit_status, sim_output] =
      thirdmedium_utils::run_solve(ctx, mechanics, 0, t_end, nsteps);

  return thirdmedium_utils::finalize_simulation(ctx, p, exit_status,
                                                sim_output);
}
