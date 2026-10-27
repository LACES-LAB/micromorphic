#include "mfem.hpp"
#include "micromorphic.hpp"
#include <string>
#include <fstream>
#include <chrono>
#include <filesystem>

int main(int argc, char** argv)
{
    // Material Parameters
    double a, A1, A2, A3, A4, A5, A6;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    
    // Boundary condition values
    double u_mag = 0., phi_mag = 0.;
    
    // I/O parameters
    std::string mesh_file, field_result_file, free_energy_result_file;
    
    // Number of load steps
    int num_increments = 1;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&mesh_file, "-mf", "--mesh_file", "Mesh file");
    args.AddOption(&field_result_file, "-frf", "--field_result_file", "Field (vtk) result file name");
    args.AddOption(&free_energy_result_file, "-ferf", "--free_energy_result_file", "Free energy result file");
    args.AddOption(&a, "-a", "--a", "a");
    args.AddOption(&A1, "-A1", "--A1", "A1");
    args.AddOption(&A2, "-A2", "--A2", "A2");
    args.AddOption(&A3, "-A3", "--A3", "A3");
    args.AddOption(&A4, "-A4", "--A4", "A4");
    args.AddOption(&A5, "-A5", "--A5", "A5");
    args.AddOption(&A6, "-A6", "--A6", "A6");
    args.AddOption(&eta, "-eta", "--eta", "eta");
    args.AddOption(&nu, "-nu", "--nu", "nu");
    args.AddOption(&kappa, "-kappa", "--kappa", "kappa");
    args.AddOption(&tau, "-tau", "--tau", "tau");
    args.AddOption(&sigma, "-sigma", "--sigma", "sigma");
    args.AddOption(&tau1, "-tau1", "--tau1", "tau1");
    args.AddOption(&tau2, "-tau2", "--tau2", "tau2");
    args.AddOption(&tau3, "-tau3", "--tau3", "tau3");
    args.AddOption(&tau4, "-tau4", "--tau4", "tau4");
    args.AddOption(&tau5, "-tau5", "--tau5", "tau5");
    args.AddOption(&tau6, "-tau6", "--tau6", "tau6");
    args.AddOption(&tau7, "-tau7", "--tau7", "tau7");
    args.AddOption(&tau8, "-tau8", "--tau8", "tau8");
    args.AddOption(&tau9, "-tau9", "--tau9", "tau9");
    args.AddOption(&tau10, "-tau10", "--tau10", "tau10");
    args.AddOption(&tau11, "-tau11", "--tau11", "tau11");
    args.AddOption(&u_mag, "-u", "--u", "Right Displacement");
    args.AddOption(&phi_mag, "-phi", "--phi", "Right/Left Micro Displacement Gradient");
    args.AddOption(&num_increments, "-i", "--increments", "Number of Load Increments");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    mfem::Mesh mesh = mfem::Mesh(mesh_file, 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<mfem::FiniteElementSpace*> fespaces(2);
    fespaces[0] = &u_space;
    fespaces[1] = &phi_space;

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1, A2, A3, A4, A5, A6);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3, tau4, 
                                tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::vector<std::unique_ptr<EssentialBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, u_mag, 0));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, 0., 1));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(4, 0.));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, phi_mag, 0));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0., 1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0., 2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0., 3));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, phi_mag, 0));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, 0., 1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, 0., 2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, 0., 3));

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Physical));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);
    
    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-8);
    cns.SetMaxIter(100);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);
    
    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space_2 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    mfem::GridFunction E(&dg_space_2);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction S(&dg_space_2);
    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK2, 2>(u, phi, material, S);

    mfem::GridFunction P(&dg_space_2);
    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK1, 2>(u, phi, material, P);

    mfem::GridFunction sigma_(&dg_space_2);
    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 2>(u, phi, material, sigma_);

    double free_energy = GetMicromorphicFungHelmholtzEnergy<NonlinearFormulation::Physical, 2>(u, phi, material);

    std::ofstream file(field_result_file);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    E.SaveVTK(file, "E", 0);
    sigma_.SaveVTK(file, "sigma", 0);
    P.SaveVTK(file, "P", 0);
    S.SaveVTK(file, "S", 0);
    file.close();
    
    if (std::filesystem::exists(free_energy_result_file))
    {
        std::ofstream file_stream(free_energy_result_file, std::ios::app);
        file_stream << u_mag << ", " << free_energy << "\n";
        file_stream.close();
    } 
    else 
    {
        std::ofstream file_stream(free_energy_result_file);
        file_stream << "# Total Helmholtz free energy for each strain\n";
        file_stream << u_mag << ", " << free_energy << "\n";
        file_stream.close();
    }

    return 0;
}
