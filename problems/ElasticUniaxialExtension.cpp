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
    std::string MeshFile, ResultDirectory;
    double Force = 0.;
    int BoundaryConditionType = 0;

    // Parse command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result Directory");
    args.AddOption(&lambda, "-lambda", "--lambda", "lambda");
    args.AddOption(&mu, "-mu", "--mu", "mu");
    args.AddOption(&BoundaryConditionType, "-bct", "--BoundaryConditionType", "Boundary Condition Type");
    args.AddOption(&Force, "-f", "--Force", "Right Edge Force");
    args.Parse();

    MFEM_VERIFY(BoundaryConditionType == 0 || BoundaryConditionType == 1, 
                "BoundaryConditionType must be 0 (force) or 1 (displacement).");

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_fec = mfem::DG_FECollection(0, mesh.Dimension());
    auto dg_fespace = mfem::FiniteElementSpace(&mesh, &dg_fec, 1);

    auto LambdaGridFunc = mfem::GridFunction(&dg_fespace);
    auto MuGridFunc = mfem::GridFunction(&dg_fespace);

    for(unsigned int el=0; el<dg_fespace.GetNE(); el++)
    {
        const mfem::FiniteElement *FE = dg_fespace.GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 1);
        const mfem::IntegrationPoint &int_point = int_rule->IntPoint(0);
        mfem::ElementTransformation *Tr = dg_fespace.GetElementTransformation(el);
        Tr->SetIntPoint(&int_point);

        mfem::Vector IntPointCoords(dg_fespace.GetMesh()->SpaceDimension());
        IntPointCoords = 0.;
        Tr->Transform(int_point, IntPointCoords);
        
        /*
        // Determine index for the location
        unsigned int ii = std::floor(IntPointCoords[0]*NumberOfEdgeElements);
        unsigned int jj = std::floor(IntPointCoords[1]*NumberOfEdgeElements);
        
        // Populate GridFunction values based on 4 times the distribution fluctuation
        LambdaGridFunc[el] = Lambda*(1. + RandomField[jj*NumberOfEdgeElements+ii]);
        MuGridFunc[el] = Mu*(1. +  RandomField[jj*NumberOfEdgeElements+ii]);
        */

        double Factor = 1. + (std::pow(IntPointCoords[0], 2) - IntPointCoords[0]) / 2.;
        LambdaGridFunc[el] = lambda * Factor;
        MuGridFunc[el] = mu * Factor;
    }

    auto lambda_coeff= mfem::GridFunctionCoefficient(&LambdaGridFunc);
    auto mu_coeff = mfem::GridFunctionCoefficient(&MuGridFunc);

    auto a = mfem::BilinearForm(&u_space);
    a.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda_coeff, mu_coeff));
    a.Assemble();

    auto u = mfem::GridFunction(&u_space);
    auto b = mfem::LinearForm(&u_space);

    mfem::Array<int> DirichletBCDOFs; // Global array
    mfem::Array<int> LeftEdgeDirichletBCDOFs, RightEdgeDirichletBCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0}), RightEdge({0, 1, 0, 0, 0});

    double E0 = mu*(3.*lambda + 2.*mu)/(lambda + mu);

    if (BoundaryConditionType == 0)
    {
        u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Sort();

        auto xForceComponent = mfem::Vector({0., Force, 0., 0., 0.});
        auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
        BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForceComponent));
        BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));
        b.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
        b.Assemble();
    }
    else if (BoundaryConditionType == 1)
    {   
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        for(unsigned int ii=0; ii<RightEdgeDirichletBCDOFs.Size(); ii++)
        {
            u[RightEdgeDirichletBCDOFs[ii]] = Force/E0;
        }
        
        u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(RightEdgeDirichletBCDOFs);

        b = 0.;
    }
    DirichletBCDOFs.Sort();

    mfem::SparseMatrix A;
    mfem::Vector B, X;   
    a.FormLinearSystem(DirichletBCDOFs, u, b, A, X, B);

    auto UMF_solver = mfem::UMFPackSolver(A, true);
    UMF_solver.Mult(B, X);
    a.RecoverFEMSolution(X, b, u);

    if (BoundaryConditionType == 0)
    {
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        double EdgeDisplacementSum = 0.;
        for (unsigned int jj=0; jj<RightEdgeDirichletBCDOFs.Size(); jj++)
        {
            EdgeDisplacementSum += u[RightEdgeDirichletBCDOFs[jj]];
        }
        double AverageEdgeDisplacement = EdgeDisplacementSum / (double)(RightEdgeDirichletBCDOFs.Size());

        std::ofstream File(ResultDirectory + "u_elastic.txt");
        File << "# Edge displacement for an equivalent force boundary condition.\n";
        File << AverageEdgeDisplacement << "\n";
        File.close();

        std::ofstream File2(ResultDirectory + "elastic_force_result.vtk");
        File2.precision(16);
        mesh.PrintVTK(File2, 0);
        u.SaveVTK(File2, "u", 0);
        File2.close();
    }
    else if (BoundaryConditionType == 1)
    {
        auto StiffnessMatrix = mfem::BilinearForm(&u_space);
        StiffnessMatrix.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda_coeff, mu_coeff));
        StiffnessMatrix.Assemble();
        
        mfem::GridFunction f(&u_space);
        f = 0.;
        StiffnessMatrix.SpMat().AddMult(u, f);
        
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        double TotalForce = 0.;
        for (unsigned int jj=0; jj<RightEdgeDirichletBCDOFs.Size(); jj++)
        {
            TotalForce += f[RightEdgeDirichletBCDOFs[jj]];
        }

        std::ofstream File(ResultDirectory + "f_elastic.txt");
        File << "# Edge reaction force for an equivalent displacement boundary condition.\n";
        File << TotalForce << "\n";
        File.close();
    }

    return 0;
}
