#include <fstream>
#include <string>
#include <chrono>
#include "mfem.hpp"
#include "affine.hpp"
#include "utilities.hpp"

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6;

    // Boundary conditions
    double u_y, phi_yy;
    
    // I/O parameters
    std::string MeshFile, ResultFile;
    
    // Load stepping
    int num_increments;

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
    args.AddOption(&u_y, "-u_y", "--u_y", "Vertical top displacement");
    args.AddOption(&phi_yy, "-phi_yy", "--phi_yy", "yy micro displacement gradient");
    args.AddOption(&num_increments, "-i", "--increments", "Number of load increments");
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

    mfem::GridFunction u(&u_space);
    u = 0.;
    mfem::GridFunction f(&u_space);
    f = 0.;

    auto a_coeff = mfem::ConstantCoefficient(a);
    auto A1_coeff = mfem::ConstantCoefficient(A1);
    auto A2_coeff = mfem::ConstantCoefficient(A2);
    auto A3_coeff = mfem::ConstantCoefficient(A3);
    auto A4_coeff = mfem::ConstantCoefficient(A4);
    auto A5_coeff = mfem::ConstantCoefficient(A5);
    auto A6_coeff = mfem::ConstantCoefficient(A6);

    std::vector<std::unique_ptr<DisplacementBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(5, 0., 0));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(5, u_y, 1));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(7, 0.));

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new FungExponentialIntegrator(a_coeff, A1_coeff, A2_coeff, A3_coeff, 
                                                        A4_coeff, A5_coeff, A6_coeff));
    B.SetEssentialBoundaryConditions(ess_bcs, f, u);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-8);
    cns.SetMaxIter(40);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, f, u);

    auto end = std::chrono::system_clock::now();
    std::chrono::duration<double> elapsed = end - start;

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto E = mfem::GridFunction(&dg_tensor_space);
    CalcGreenLagrangeStrain(u, E);

    auto S = mfem::GridFunction(&dg_tensor_space);
    CalcFungPK2Stress(u, a_coeff, A1_coeff, A2_coeff, A3_coeff, 
                        A4_coeff, A5_coeff, A6_coeff, S);

    auto P = mfem::GridFunction(&dg_tensor_space);
    CalcFungPK1Stress(u, a_coeff, A1_coeff, A2_coeff, A3_coeff, 
                        A4_coeff, A5_coeff, A6_coeff, P);
                        
    auto sigma = mfem::GridFunction(&dg_tensor_space);
    CalcFungCauchyStress(u, a_coeff, A1_coeff, A2_coeff, A3_coeff, 
                            A4_coeff, A5_coeff, A6_coeff, sigma);
    
    double free_energy = GetFungHelmholtzEnergy(u, a_coeff, A1_coeff, A2_coeff, A3_coeff, 
                                                A4_coeff, A5_coeff, A6_coeff);

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    E.SaveVTK(file, "E", 0);
    S.SaveVTK(file, "S", 0);
    P.SaveVTK(file, "P", 0);
    sigma.SaveVTK(file, "sigma", 0);
    file.close();

    return 0;
}
