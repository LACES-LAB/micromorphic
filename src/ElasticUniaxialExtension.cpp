#include <fstream>
#include <string>
#include <sstream>
#include <cmath>
#include <iostream>
#include "mfem.hpp"
 
int main(int argc, char** argv)
{
    // Initialize material paramters
    double Lambda, Mu;
    
    // Initialize command line option parameters
    std::string MeshFile, ResultDirectory;
    double Force = 0.;
    int BoundaryConditionType = 0;

    // Populate above paramters from the command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-M", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-R", "--ResultDirectory", "Result Directory");
    args.AddOption(&Lambda, "-l", "--Lambda", "Lambda");
    args.AddOption(&Mu, "-m", "--Mu", "Mu");
    args.AddOption(&BoundaryConditionType, "-B", "--BoundaryConditionType", "Boundary Condition Type");
    args.AddOption(&Force, "-F", "--Force", "Right Edge Force");
    args.Parse();

    MFEM_VERIFY(BoundaryConditionType == 0 || BoundaryConditionType == 1, 
                "BoundaryConditionType must be 0 (force) or 1 (displacement).");

    // Create mesh object
    mfem::Mesh *mesh = new mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh->SpaceDimension();

    // Define type and order of FE space for u
    auto *u_ec = new mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto *u_space = new mfem::FiniteElementSpace(mesh, u_ec, dim);

    // DG finite element space for material property grid function coefficient
    auto *mat_prop_fec = new mfem::DG_FECollection(0, mesh->Dimension());
    auto *mat_prop_fespace = new mfem::FiniteElementSpace(mesh, mat_prop_fec, 1);
    /*
    std::ifstream file(ResultDirectory + "RFG.txt");
    std::string line;
    mfem::Vector RandomField(mesh->GetNE());
    unsigned int NumberOfEdgeElements = (unsigned int)std::floor(std::sqrt(mat_prop_fespace->GetNE()));
    
    // Populate the random field
    if (file.is_open())
    {
        unsigned int ii = 0;
        while (std::getline(file, line))
        {
            std::stringstream ss(line);
            std::string val;
            while(std::getline(ss, val, ','))
            {
                RandomField[ii] = std::stod(val);
                ii++;
            }
        }
    }
    else
    {
        std::cerr << "unable to open RFG.txt\n";
        return 1;
    }
    */

    // Create GridFunctions for each coefficient
    auto LambdaGridFunc = mfem::GridFunction(mat_prop_fespace);
    auto MuGridFunc = mfem::GridFunction(mat_prop_fespace);

    // Correct ordering to the GridFunction format
    for(unsigned int el=0; el<mat_prop_fespace->GetNE(); el++)
    {
        const mfem::FiniteElement *FE = mat_prop_fespace->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 1);
        const mfem::IntegrationPoint &int_point = int_rule->IntPoint(0);
        mfem::ElementTransformation *Tr = mat_prop_fespace->GetElementTransformation(el);
        Tr->SetIntPoint(&int_point);

        mfem::Vector IntPointCoords(mat_prop_fespace->GetMesh()->SpaceDimension());
        IntPointCoords = 0.0;
        Tr->Transform(int_point, IntPointCoords);
        /*
        // Determine index for the location
        unsigned int ii = std::floor(IntPointCoords[0]*NumberOfEdgeElements);
        unsigned int jj = std::floor(IntPointCoords[1]*NumberOfEdgeElements);
        
        // Populate GridFunction values based on 4 times the distribution fluctuation
        LambdaGridFunc[el] = Lambda*(1. + RandomField[jj*NumberOfEdgeElements+ii]);
        MuGridFunc[el] = Mu*(1. +  RandomField[jj*NumberOfEdgeElements+ii]);
        */
        // Set material paramters over the domain
        double Factor = 1. + (std::pow(IntPointCoords[0], 2) - IntPointCoords[0]) / 2.;
        LambdaGridFunc[el] = Lambda * Factor;
        MuGridFunc[el] = Mu * Factor;
    }

    // Create Coefficients for each of the material property grid Functions.
    //auto LambdaCoeff = mfem::GridFunctionCoefficient(&LambdaGridFunc);
    //auto MuCoeff = mfem::GridFunctionCoefficient(&MuGridFunc);
    auto LambdaCoeff = mfem::ConstantCoefficient(Lambda);
    auto MuCoeff = mfem::ConstantCoefficient(Mu);

    // Assemble the stiffness matrix 
    auto *a = new mfem::BilinearForm(u_space);
    a->AddDomainIntegrator(new mfem::ElasticityIntegrator(LambdaCoeff, MuCoeff));
    a->Assemble();

    // Define solution grid function
    auto u = mfem::GridFunction(u_space);

    // Assemble the right hand side vector
    auto *b = new mfem::LinearForm(u_space);

    // Define boundary condition arrays
    mfem::Array<int> DirichletBCDOFs; // Global array
    mfem::Array<int> LeftEdgeDirichletBCDOFs, RightEdgeDirichletBCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0}), RightEdge({0, 1, 0, 0, 0});

    double E0 = Mu*(3.*Lambda + 2.*Mu)/(Lambda + Mu);

    // Get the essential DOFs
    if (BoundaryConditionType == 0)
    {
        // Get all essential dofs
        u_space->GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Sort();

        // Assemble the right hand side vector
        auto xForceComponent = mfem::Vector({0., Force, 0., 0., 0.});
        auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
        BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForceComponent));
        BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));
        b->AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
        b->Assemble();
    }
    else if (BoundaryConditionType == 1)
    {   
        // Set displacement values in the solution vector
        u_space->GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        for(unsigned int ii=0; ii<RightEdgeDirichletBCDOFs.Size(); ii++)
        {
            u[RightEdgeDirichletBCDOFs[ii]] = Force/E0;
        }
        
        // Gather all essential dofs for both left and right edges
        u_space->GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        u_space->GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        DirichletBCDOFs.Append(RightEdgeDirichletBCDOFs);

        *b = 0.; // Set RHS to zero
    }
    DirichletBCDOFs.Sort();

    // Form linear system
    mfem::SparseMatrix A;
    mfem::Vector B, X;   
    a->FormLinearSystem(DirichletBCDOFs, u, *b, A, X, B);

    // Solve the linear system and recover the solution to GridFunction u
    auto UMF_solver = mfem::UMFPackSolver(A, true);
    UMF_solver.Mult(B, X);
    a->RecoverFEMSolution(X, *b, u);

    if (BoundaryConditionType == 0)
    {
        // Determine the average edge displacement
        u_space->GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        double EdgeDisplacementSum = 0.;
        for (unsigned int jj=0; jj<RightEdgeDirichletBCDOFs.Size(); jj++)
        {
            EdgeDisplacementSum += u[RightEdgeDirichletBCDOFs[jj]];
        }
        double AverageEdgeDisplacement = EdgeDisplacementSum / (double)(RightEdgeDirichletBCDOFs.Size());

        // Write to file
        std::ofstream File(ResultDirectory + "u_elastic.txt");
        File << "# Edge displacement for an equivalent force boundary condition.\n";
        File << AverageEdgeDisplacement << "\n";
        File.close();

        std::ofstream File2(ResultDirectory + "elastic_force_result.vtk");
        File2.precision(16);
        mesh->PrintVTK(File2, 0);
        u.SaveVTK(File2, "u", 0);
        File2.close();
    }
    else if (BoundaryConditionType == 1)
    {
        // Assemble mock stiffness matrix for force vector
        auto *StiffnessMatrix = new mfem::BilinearForm(u_space);
        StiffnessMatrix->AddDomainIntegrator(new mfem::ElasticityIntegrator(LambdaCoeff, MuCoeff));
        StiffnessMatrix->Assemble();
        
        // Determine edge force
        mfem::GridFunction f(u_space);
        f = 0.;
        StiffnessMatrix->SpMat().AddMult(u, f);
        delete StiffnessMatrix;
        
        u_space->GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        // Get total edge force
        double TotalForce = 0.;
        for (unsigned int jj=0; jj<RightEdgeDirichletBCDOFs.Size(); jj++)
        {
            TotalForce += f[RightEdgeDirichletBCDOFs[jj]];
        }

        // Write to file
        std::ofstream File(ResultDirectory + "f_elastic.txt");
        File << "# Edge reaction force for an equivalent displacement boundary condition.\n";
        File << TotalForce << "\n";
        File.close();
    }

    delete mesh;
    delete u_ec, u_space;
    delete a, b;
    delete mat_prop_fec, mat_prop_fespace;

    return 0;
}
