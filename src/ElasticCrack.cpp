#include <fstream>
#include <string>
#include "mfem.hpp"
#include "MicromorphicStressStrain.hpp"

int main(int argc, char *argv[])
{
    // Material parameters
    double Mu, Lambda;
    
    // Simulation parameters
    std::string MeshFile, ResultDirectory;
    double uBC = 0.;
    int II;

    // Parse command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result Directory");
    args.AddOption(&Mu, "-m", "--Mu", "Mu");
    args.AddOption(&Lambda, "-l", "--Lambda", "Lambda");
    args.AddOption(&uBC, "-d", "--uBC", "Displacement Space Boundary Condition");
    args.AddOption(&II, "-II", "--II", "Utility Index");
    args.Parse();

    auto MuCoeff = mfem::ConstantCoefficient(Mu);
    auto LambdaCoeff = mfem::ConstantCoefficient(Lambda);

    auto mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto u = mfem::GridFunction(&u_space);
    auto b = mfem::LinearForm(&u_space);

    mfem::Array<int> DirichletBCDOFs;
    mfem::Array<int> TopEdgeDirichletBCDOFs, BottomEdgeDirichletBCDOFs;
    mfem::Array<int> TopEdge({0, 0, 0, 0, 1, 0, 0}), BottomEdge({0, 0, 0, 0, 0, 0, 1});
    
    /*
    u_space.GetEssentialTrueDofs(TopEdge, TopEdgeDirichletBCDOFs, 1);
    for (int ii=0; ii<TopEdgeDirichletBCDOFs.Size(); ii++)
    {
        u[TopEdgeDirichletBCDOFs[ii]] = uBC;
    }
    u_space.GetEssentialTrueDofs(TopEdge, TopEdgeDirichletBCDOFs);
    DirichletBCDOFs.Append(TopEdgeDirichletBCDOFs);
    */

    auto yForceComponent = mfem::Vector({0., 0., 0., 0., uBC, 0., 0.});
    auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
    BoundaryForce.Set(0, new mfem::ConstantCoefficient(0.));
    BoundaryForce.Set(1, new mfem::PWConstCoefficient(yForceComponent));
    b.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
    b.Assemble();

    u_space.GetEssentialTrueDofs(BottomEdge, BottomEdgeDirichletBCDOFs);
    DirichletBCDOFs.Append(BottomEdgeDirichletBCDOFs);

    auto a = mfem::BilinearForm(&u_space);
    a.AddDomainIntegrator(new mfem::ElasticityIntegrator(LambdaCoeff, MuCoeff));
    a.Assemble();

    mfem::SparseMatrix A;
    mfem::Vector B, X;   
    a.FormLinearSystem(DirichletBCDOFs, u, b, A, X, B);

    auto UMF_solver = mfem::UMFPackSolver(A, true);
    UMF_solver.Mult(B, X);
    a.RecoverFEMSolution(X, b, u);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_scalar_space = mfem::FiniteElementSpace(&mesh, &dg_ec, 1);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto eps = mfem::GridFunction(&dg_tensor_space);
    auto sigma = mfem::GridFunction(&dg_tensor_space);
    auto VonMisesStress = mfem::GridFunction(&dg_scalar_space);

    CalcStrain(u, eps);
    CalcCauchyStress(eps, MuCoeff, LambdaCoeff, sigma);
    CalcVonMisesStress(sigma, VonMisesStress);

    std::string filename = ResultDirectory + "elastic_result_" + std::to_string(II) + ".vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    sigma.SaveVTK(file, "sigma", 0);
    VonMisesStress.SaveVTK(file, "VonMisesStress", 0);
    file.close();

    return 0;
}
