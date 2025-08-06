#include <fstream>
#include <string>
#include "mfem.hpp"
#include "micromorphic.hpp"

int main(int argc, char *argv[])
{
    // Material parameters
    double mu, lambda;
    
    // Simulation parameters
    std::string MeshFile, ResultDirectory;
    double TopForce = 0.;
    int II = 0;

    // Parse command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh file");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result directory");
    args.AddOption(&II, "-idx", "--index", "Utility index");
    args.AddOption(&mu, "-mu", "--mu", "mu");
    args.AddOption(&lambda, "-lambda", "--lambda", "lambda");
    args.AddOption(&TopForce, "-tf", "--TopForce", "Top edge force magnitude");
    args.Parse();

    auto mu_coeff = mfem::ConstantCoefficient(mu);
    auto lambda_coeff = mfem::ConstantCoefficient(lambda);

    auto mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto u = mfem::GridFunction(&u_space);
    auto b = mfem::LinearForm(&u_space);

    mfem::Array<int> DirichletBCDOFs;
    mfem::Array<int> TopEdgeDirichletBCDOFs, BottomEdgeDirichletBCDOFs;
    mfem::Array<int> TopEdge({0, 0, 0, 0, 1, 0, 0}), BottomEdge({0, 0, 0, 0, 0, 0, 1});
    
    auto yForceComponent = mfem::Vector({0., 0., 0., 0., TopForce, 0., 0.});
    auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
    BoundaryForce.Set(0, new mfem::ConstantCoefficient(0.));
    BoundaryForce.Set(1, new mfem::PWConstCoefficient(yForceComponent));
    b.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
    b.Assemble();

    u_space.GetEssentialTrueDofs(BottomEdge, BottomEdgeDirichletBCDOFs);
    DirichletBCDOFs.Append(BottomEdgeDirichletBCDOFs);

    auto a = mfem::BilinearForm(&u_space);
    a.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda_coeff, mu_coeff));
    a.Assemble();

    mfem::SparseMatrix A;
    mfem::Vector B, X;   
    a.FormLinearSystem(DirichletBCDOFs, u, b, A, X, B);

    auto UMF_solver = mfem::UMFPackSolver(A, true);
    UMF_solver.Mult(B, X);
    a.RecoverFEMSolution(X, b, u);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto eps = mfem::GridFunction(&dg_tensor_space);
    auto sigma = mfem::GridFunction(&dg_tensor_space);

    CalcStrain(u, eps);
    CalcCauchyStress(eps, mu_coeff, lambda_coeff, sigma);

    std::string filename = ResultDirectory + "elastic_result_" + std::to_string(II) + ".vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    sigma.SaveVTK(file, "sigma", 0);
    file.close();

    return 0;
}
