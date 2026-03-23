#include <fstream>
#include <string>
#include <sstream>
#include <cmath>
#include <iostream>
#include "mfem.hpp"
 
int main(int argc, char** argv)
{
    // Material parameters
    double lambda, mu;
    
    // Simulation parameters
    std::string MeshFile, ResultFile;
    double u_bdr = 0., f_bdr = 0;
    int BCType = 0;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh file");
    args.AddOption(&ResultFile, "-rf", "--ResultFile", "Result file");
    args.AddOption(&lambda, "-lambda", "--lambda", "lambda");
    args.AddOption(&mu, "-mu", "--mu", "mu");
    args.AddOption(&u_bdr, "-u", "--Displacement", "Right edge displacement");
    args.AddOption(&f_bdr, "-f", "--Force", "Right edge force");
    args.AddOption(&BCType, "-b", "--BCType", "Boundary condition type");
    args.Parse();

    MFEM_VERIFY(BCType == 0 || BCType == 1, "BCType must be 1 (displacement) or 1 (force).");

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto lambda_coeff = mfem::ConstantCoefficient(lambda);
    auto mu_coeff = mfem::ConstantCoefficient(mu);

    auto a = mfem::BilinearForm(&u_space);
    a.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda_coeff, mu_coeff));
    a.Assemble();

    auto u = mfem::GridFunction(&u_space);
    auto b = mfem::LinearForm(&u_space);

    mfem::Array<int> DirichletBCDOFs; // Global array
    mfem::Array<int> LeftEdgeDirichletBCDOFs, RightEdgeDirichletBCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0, 0}), RightEdge({0, 1, 0, 0, 0, 0});

    if (BCType == 0)
    {   
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        for(int i=0; i<RightEdgeDirichletBCDOFs.Size(); i++)
        {
            u[RightEdgeDirichletBCDOFs[i]] = u_bdr;
        }
        
        u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(RightEdgeDirichletBCDOFs);

        b = 0.;
    }
    else if (BCType == 1)
    {
        u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Sort();

        auto xForceComponent = mfem::Vector({0., f_bdr, 0., 0., 0., 0.});
        auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
        BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForceComponent));
        BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));
        b.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
        b.Assemble();
    }

    mfem::SparseMatrix A;
    mfem::Vector B, X;   
    a.FormLinearSystem(DirichletBCDOFs, u, b, A, X, B);

    auto UMF_solver = mfem::UMFPackSolver(A, true);
    UMF_solver.Mult(B, X);
    a.RecoverFEMSolution(X, b, u);

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    file.close();

    return 0;
}
