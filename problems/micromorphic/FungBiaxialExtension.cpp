#include <string>
#include <fstream>
#include <chrono>
#include <filesystem>
#include "mfem.hpp"
#include "micromorphic.hpp"

int main(int argc, char** argv)
{
    // Material Parameters
    double a, A1, A2, A3, A4, A5, A6;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    
    // Boundary condition values
    double T_mag = 1e6, phi_xx = 0., phi_yy = 0.;
    
    // I/O parameters
    std::string MeshFile, ResultFile;
    int output_csv = 0;

    int num_increments = 1; // Number of load increments

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultFile, "-rf", "--ResultFile", "Result File");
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
    args.AddOption(&T_mag, "-T", "--T", "Traction Magnitude");
    args.AddOption(&phi_xx, "-phi_xx", "--phi_xx", "xx Micro Displacement Gradient Component");
    args.AddOption(&phi_yy, "-phi_yy", "--phi_yy", "yy Micro Displacement Gradient Component");
    args.AddOption(&num_increments, "-i", "--increments", "Number of Load Increments");
    args.AddOption(&output_csv, "-o", "--output_csv", "Output the CSV Data Files");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    auto start = std::chrono::system_clock::now();

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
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
      
    double L = 0.025;
    std::vector<std::unique_ptr<EssentialBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(mfem::Vector({0., 0.}), 0.));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(mfem::Vector({0., L}), 0., 0));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(mfem::Vector({L, 0.}), 0., 1));

    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, phi_xx, 0));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, 0., 1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, 0., 2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, phi_yy, 3));

    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, phi_xx, 0));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0., 1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0., 2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, phi_yy, 3));

    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(3, phi_xx, 0));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(3, 0., 1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(3, 0., 2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(3, phi_yy, 3));

    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, phi_xx, 0));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, 0., 1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, 0., 2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(4, phi_yy, 3));

    std::vector<std::unique_ptr<TractionBC>> tr_bcs;
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(1, -T_mag, 1));
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(2, T_mag, 0));
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(3, T_mag, 1));
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(4, -T_mag, 0));
    
    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material));
    B.AddBoundaryIntegrator(new MicromorphicPK1TractionIntegrator());
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);
    B.SetTractionBoundaryConditions(tr_bcs);
    
    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-8);
    cns.SetMaxIter(100);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, b, x);

    auto end = std::chrono::system_clock::now();
    std::chrono::duration<double> elapsed = end - start;

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);
    
    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space_2 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    mfem::GridFunction E(&dg_space_2);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction sigma_(&dg_space_2);
    CalcMicromorphicFungUnsymCauchyStress<2>(u, phi, material, sigma_);

    mfem::GridFunction P(&dg_space_2);
    CalcMicromorphicFungUnsymPK1Stress<2>(u, phi, material, P);

    mfem::GridFunction S(&dg_space_2);
    CalcMicromorphicFungUnsymPK2Stress<2>(u, phi, material, S);

    double free_energy = GetMicromorphicFungHelmholtzEnergy<2>(u, phi, material);

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    E.SaveVTK(file, "E", 0);
    sigma_.SaveVTK(file, "sigma", 0);
    P.SaveVTK(file, "P", 0);
    S.SaveVTK(file, "S", 0);
    file.close();
    
    if (output_csv)
    {
        std::string DOF_file_name = "../results/BiaxialExtension/micromorphic_Fung_DOF.csv";
        if (std::filesystem::exists(DOF_file_name)) 
        {
            std::ofstream DOF_file(DOF_file_name, std::ios::app);
            DOF_file << T_mag << ", " << x.Size() << "\n";
            DOF_file.close();
        } 
        else 
        {
            std::ofstream DOF_file(DOF_file_name);
            DOF_file << "# DOF counts\n";
            DOF_file << T_mag << ", " << x.Size() << "\n";
            DOF_file.close();
        }

        std::string solve_time_file_name = "../results/BiaxialExtension/micromorphic_Fung_solve_time.csv";
        if (std::filesystem::exists(solve_time_file_name)) 
        {
            std::ofstream solve_time_file(solve_time_file_name, std::ios::app);
            solve_time_file << T_mag << ", " << elapsed.count() << "\n";
            solve_time_file.close();
        } 
        else 
        {
            std::ofstream solve_time_file(solve_time_file_name);
            solve_time_file << "# Solve times for each strain\n";
            solve_time_file << T_mag << ", " << elapsed.count() << "\n";
            solve_time_file.close();
        }
    
        std::string free_energy_file_name = "../results/BiaxialExtension/micromorphic_Fung_free_energy.csv";
        if (std::filesystem::exists(free_energy_file_name))
        {
            std::ofstream free_energy_file(free_energy_file_name, std::ios::app);
            free_energy_file << T_mag << ", " << free_energy << "\n";
            free_energy_file.close();
        } 
        else 
        {
            std::ofstream free_energy_file(free_energy_file_name);
            free_energy_file << "# Total Helmholtz free energy for each strain\n";
            free_energy_file << T_mag << ", " << free_energy << "\n";
            free_energy_file.close();
        }
    }

    return 0;
}
