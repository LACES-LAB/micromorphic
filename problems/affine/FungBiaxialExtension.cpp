#include <fstream>
#include <string>
#include <filesystem>
#include "mfem.hpp"
#include "affine.hpp"

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6;
    
    // Boundary condition values
    double T_mag = 1e6, L = 0.025; // Square edge length
    
    // I/O parameters
    std::string mesh_file, field_result_file, free_energy_result_file, disp_grad_result_file;
    
    // Number of load steps
    int num_increments = 1;

    // Determines whether the displacement gradient .csv is saved or not
    int bc_type = 0;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&mesh_file, "-mf", "--mesh_file", "Mesh file");
    args.AddOption(&field_result_file, "-frf", "--field_result_file", "Field (vtk) result file name");
    args.AddOption(&free_energy_result_file, "-ferf", "--free_energy_result_file", "Free energy result file");
    args.AddOption(&disp_grad_result_file, "-dgrf", "--disp_grad_result_file", "Displacement gradient result file");
    args.AddOption(&a, "-a", "--a", "a");
    args.AddOption(&A1, "-A1", "--A1", "A1");
    args.AddOption(&A2, "-A2", "--A2", "A2");
    args.AddOption(&A3, "-A3", "--A3", "A3");
    args.AddOption(&A4, "-A4", "--A4", "A4");
    args.AddOption(&A5, "-A5", "--A5", "A5");
    args.AddOption(&A6, "-A6", "--A6", "A6");
    args.AddOption(&T_mag, "-T", "--T_mag", "TractionMagnitude");
    args.AddOption(&num_increments, "-i", "--increments", "Number of Load Increments");
    args.AddOption(&bc_type, "-bct", "--bc_type", "if 1 outputs displacement gradient .csv");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    mfem::Mesh mesh = mfem::Mesh(mesh_file.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    mfem::GridFunction u(&u_space);
    u = 0.;
    mfem::GridFunction f(&u_space);
    f = 0.;

    auto material = AffineFungMaterial(a, A1, A2, A3, A4, A5, A6);

    std::vector<std::unique_ptr<DisplacementBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(mfem::Vector({0., 0.}), 0.));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(mfem::Vector({0., L}), 0., 0));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(mfem::Vector({L, 0.}), 0., 1));

    std::vector<std::unique_ptr<CauchyTractionBC>> tr_bcs;
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(1, -T_mag, 1));
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(2, T_mag, 0));
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(3, T_mag, 1));
    tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(4, -T_mag, 0));

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.AddBoundaryIntegrator(new AffinePK1TractionIntegrator());
    B.SetEssentialBoundaryConditions(ess_bcs, f, u);
    B.SetTractionBoundaryConditions(tr_bcs);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-8);
    cns.SetMaxIter(40);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, f, u);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto E = mfem::GridFunction(&dg_tensor_space);
    CalcGreenLagrangeStrain(u, E);

    auto S = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungStress<StressConfiguration::PK2, 2>(u, material, S);

    auto P = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungStress<StressConfiguration::PK1, 2>(u, material, P);
                        
    auto sigma = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungStress<StressConfiguration::Cauchy, 2>(u, material, sigma);

    std::ofstream file(field_result_file);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    E.SaveVTK(file, "E", 0);
    S.SaveVTK(file, "S", 0);
    P.SaveVTK(file, "P", 0);
    sigma.SaveVTK(file, "sigma", 0);
    file.close();

    if (!disp_grad_result_file.empty() && (bc_type == 1))
    {
        auto Grad_u = mfem::GridFunction(&dg_tensor_space);
        CalcDisplacementGradient(u, Grad_u);

        SaveH1DisplacementGradient(Grad_u, disp_grad_result_file);
    }

    if (!free_energy_result_file.empty())
    {
        double free_energy = GetAffineFungHelmholtzEnergy<2>(u, material);

        if (std::filesystem::exists(free_energy_result_file))
        {
            std::ofstream file(free_energy_result_file, std::ios::app);
            file << T_mag << ", " << free_energy << "\n";
            file.close();
        } 
        else 
        {
            std::ofstream file(free_energy_result_file);
            file << "# Total Helmholtz free energy for each traction\n";
            file << T_mag << ", " << free_energy << "\n";
            file.close();
        }
    }

    return 0;
}
