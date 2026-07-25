#include <fstream>
#include <string>
#include <chrono>
#include "mfem.hpp"
#include "affine.hpp"

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6;

    // Boundary conditions
    double u_y = 0., T = 0.;
    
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
    args.AddOption(&T, "-T", "--T", "Vertical top traction");
    args.AddOption(&num_increments, "-i", "--increments", "Number of load increments");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    mfem::GridFunction u(&u_space);
    u = 0.;
    mfem::GridFunction f(&u_space);
    f = 0.;

    auto material = AffineFungMaterial(a, A1, A2, A3, A4, A5, A6);

    std::vector<std::unique_ptr<DisplacementBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(7, 0.));

    std::vector<std::unique_ptr<CauchyTractionBC>> tr_bcs;

    if (u_y > 0.)
    {
        ess_bcs.emplace_back(std::make_unique<DisplacementBC>(5, 0., 0));
        ess_bcs.emplace_back(std::make_unique<DisplacementBC>(5, u_y, 1));
    }
    else if (T > 0.)
    {
        tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(5, T, 1));
    }

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.SetEssentialBoundaryConditions(ess_bcs, f, u);
    
    if (T > 0.)
    {
        B.AddBoundaryIntegrator(new AffinePK1TractionIntegrator());
        B.SetTractionBoundaryConditions(tr_bcs);
    }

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
                        
    auto sigma = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungCauchyStress<2>(u, material, sigma);

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    E.SaveVTK(file, "E", 0);
    sigma.SaveVTK(file, "sigma", 0);
    file.close();

    return 0;
}
