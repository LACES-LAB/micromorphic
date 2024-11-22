#include <fstream>
#include <string>
#include <sstream>
#include <cmath>
#include <iostream>
#include "mfem.hpp"
#include "MicromorphicIntegrator.hpp"
#include "GlobalStaticCondensation.hpp"
#include "MicromorphicWeakBoundaryConditions.hpp"

int main(int argc, char *argv[])
{
    // Initialize material parameters
    double Lambda, Mu, A1, A2, b1, b2, c1, c2;
    
    // Initialize simulation info
    std::string MeshFile, ResultDirectory;    
    int II = 0, JJ = 0;
    int BoundaryConditionType = 0;
    double uBoundaryCondition = 0.;

    // Parse options from command line input
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-M", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-R", "--ResultDirectory", "Result Directory");
    args.AddOption(&II, "-II", "--II", "First Utility Index");
    args.AddOption(&JJ, "-JJ", "--JJ", "Second Utility Index");
    args.AddOption(&Lambda, "-l", "--Lambda", "Lambda");
    args.AddOption(&Mu, "-m", "--Mu", "Mu");
    args.AddOption(&A1, "-A1", "--A1", "A1");
    args.AddOption(&A2, "-A2", "--A2", "A2");
    args.AddOption(&b1, "-b1", "--b1", "b1");
    args.AddOption(&b2, "-b2", "--b2", "b2");
    args.AddOption(&c1, "-c1", "--c1", "c1");
    args.AddOption(&c2, "-c2", "--c2", "c2");
    args.AddOption(&BoundaryConditionType, "-BCT", "--BoundaryConditionType", "0 (force) or 1 (equivalent displacement)");
    args.AddOption(&uBoundaryCondition, "-uBC", "--uBoundaryCondition", "Boundary condition (force or displacement) value");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    MFEM_VERIFY(BoundaryConditionType == 0 || BoundaryConditionType == 1, 
        "BoundaryConditionType must be 0 (force) or 1 (displacement).");

    // Create mesh object
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    // Finite element space for u
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Finite element space for phi
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);
    
    // DG finite element space for material property grid function coefficient
    auto mat_prop_fec = mfem::DG_FECollection(0, dim);
    auto mat_prop_fespace = mfem::FiniteElementSpace(&mesh, &mat_prop_fec, 1);

    /*
    std::ifstream file(ResultDirectory + "RFG.txt");
    std::string line;
    mfem::Vector RandomField(mesh.GetNE());
    unsigned int NumberOfEdgeElements = (unsigned int)std::floor(std::sqrt(mat_prop_fespace.GetNE()));
    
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
    auto LambdaAlphaGridFunc = mfem::GridFunction(&mat_prop_fespace);
    auto MuAlphaGridFunc = mfem::GridFunction(&mat_prop_fespace);
    auto LambdaBetaGridFunc = mfem::GridFunction(&mat_prop_fespace);
    auto MuBetaGridFunc = mfem::GridFunction(&mat_prop_fespace);
    auto LambdaGammaGridFunc = mfem::GridFunction(&mat_prop_fespace);
    auto MuGammaGridFunc = mfem::GridFunction(&mat_prop_fespace);
    auto LambdaAGridFunc = mfem::GridFunction(&mat_prop_fespace);
    auto MuAGridFunc = mfem::GridFunction(&mat_prop_fespace);

    // Correct ordering to the GridFunction format
    for(unsigned int el=0; el<mat_prop_fespace.GetNE(); el++)
    {
        const mfem::FiniteElement *FE = mat_prop_fespace.GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 1);
        const mfem::IntegrationPoint &int_point = int_rule->IntPoint(0);
        mfem::ElementTransformation *Tr = mat_prop_fespace.GetElementTransformation(el);
        Tr->SetIntPoint(&int_point);

        mfem::Vector IntPointCoords(mat_prop_fespace.GetMesh()->SpaceDimension());
        IntPointCoords = 0.0;
        Tr->Transform(int_point, IntPointCoords);

        /*
        // Determine index for the location
        unsigned int ii = std::floor(IntPointCoords[0]*NumberOfEdgeElements);
        unsigned int jj = std::floor(IntPointCoords[1]*NumberOfEdgeElements);

        // Populate GridFunction values based on the fluctuation
        LambdaAlphaGridFunc[el] = (Lambda * b2 + 2.*c2) * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        MuAlphaGridFunc[el] = (Mu + b1 + 2.*c1) * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        LambdaBetaGridFunc[el] = (b2 + c2) * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        MuBetaGridFunc[el] = (b1 + c1) * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        LambdaGammaGridFunc[el] = b2 * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        MuGammaGridFunc[el] = b1 * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        LambdaAGridFunc[el] = A2 * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        MuAGridFunc[el] = A1 * (1. + RandomField[jj*NumberOfEdgeElements + ii]);
        */

        double Factor = 1. + (std::pow(IntPointCoords[0], 2) - IntPointCoords[0]) / 2.;

        LambdaAlphaGridFunc[el] = (Lambda * b2 + 2.*c2) * Factor;
        MuAlphaGridFunc[el] = (Mu + b1 + 2.*c1) * Factor;
        LambdaBetaGridFunc[el] = (b2 + c2) * Factor;
        MuBetaGridFunc[el] = (b1 + c1) * Factor;
        LambdaGammaGridFunc[el] = b2 * Factor;
        MuGammaGridFunc[el] = b1 * Factor;
        LambdaAGridFunc[el] = A2 * Factor;
        MuAGridFunc[el] = A1 * Factor;
    }

    // Create Coefficients for each of the material property grid Functions.
    auto LambdaAlpha = mfem::GridFunctionCoefficient(&LambdaAlphaGridFunc);
    auto MuAlpha = mfem::GridFunctionCoefficient(&MuAlphaGridFunc);
    auto LambdaBeta = mfem::GridFunctionCoefficient(&LambdaBetaGridFunc);
    auto MuBeta = mfem::GridFunctionCoefficient(&MuBetaGridFunc);
    auto LambdaGamma = mfem::GridFunctionCoefficient(&LambdaGammaGridFunc);
    auto MuGamma = mfem::GridFunctionCoefficient(&MuGammaGridFunc);
    auto LambdaA = mfem::GridFunctionCoefficient(&LambdaAGridFunc);
    auto MuA = mfem::GridFunctionCoefficient(&MuAGridFunc);

    // Block structure offsets
    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    // Solution vector
    auto x = mfem::BlockVector(block_offsets);
    x.GetBlock(0) = 0.;
    x.GetBlock(1) = 0.;
    x.SyncFromBlocks();
    x.SyncToBlocks();

    // Right hand side vector
    auto b = mfem::BlockVector(block_offsets);
    b.GetBlock(0) = 0.;
    b.GetBlock(1) = 0.;
    b.SyncFromBlocks();
    b.SyncToBlocks();
    
    // Linear form for RHS top block
    auto b3 = mfem::LinearForm(&u_space);

    // Top left block
    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIntegrator(&LambdaAlpha, &MuAlpha, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    // Top right block
    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIntegrator(&LambdaBeta, &MuBeta, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    // Bottom left block
    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIntegrator(&LambdaBeta, &MuBeta, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    // Bottom right block
    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIntegrator(&LambdaGamma, &MuGamma, &LambdaA, &MuA, Block::BottomRight));
    a4.Assemble();
    a4.Finalize();

    // Assemble the global block structured matrix
    auto A = mfem::BlockMatrix(block_offsets);
    A.SetBlock(0, 0, &(a1.SpMat()));
    A.SetBlock(0, 1, &(a2.SpMat()));
    A.SetBlock(1, 0, &(a3.SpMat()));
    A.SetBlock(1, 1, &(a4.SpMat()));
    A.Finalize();

    // Define boundary condition arrays
    mfem::Array<int> uDirichletBCDOFs, phiDirichletBCDOFs;
    mfem::Array<int> LeftEdgeDirichletBCDOFs, RightEdgeDirichletBCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0}), RightEdge({0, 1, 0, 0, 0});

    mfem::SparseMatrix B;
    mfem::Vector r;

    // Get the essential DOFs
    if (BoundaryConditionType == 0)
    {
        // Get all essential dofs
        u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        uDirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        uDirichletBCDOFs.Sort();
        
        // Assemble the right hand side top block
        b3.Update(&u_space, b.GetBlock(0), 0);
        
        auto xForceComponent = mfem::Vector({0., uBoundaryCondition, 0., 0., 0.});
        auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
        BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForceComponent));
        BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));
        b3.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
        b3.Assemble();
        b3.SyncAliasMemory(b);
        
        mfem::Array<int> BoundaryAttributes(1);
        BoundaryAttributes[0] = 4;
        AssembleConstraintMatrix(BoundaryAttributes, &u_space, &phi_space, B);
    }
    else if (BoundaryConditionType == 1)
    {   
        // Set the non-zero displacement values in the solution vector
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        for(unsigned int ii=0; ii<RightEdgeDirichletBCDOFs.Size(); ii++)
        {
            x.GetBlock(0)[RightEdgeDirichletBCDOFs[ii]] = uBoundaryCondition;
        }  
        
        // Get all essential dofs for left and right edges in u space
        u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs);
        uDirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        uDirichletBCDOFs.Append(RightEdgeDirichletBCDOFs);
        uDirichletBCDOFs.Sort();
        
        mfem::Array<int> BoundaryAttributes(2);
        BoundaryAttributes[0] = 2;
        BoundaryAttributes[1] = 4;
        AssembleConstraintMatrix(BoundaryAttributes, &u_space, &phi_space, B);
    }
        
    // Use static condensation to eliminate essential BCs and regularize matrix
    auto cond_sys = GlobalStaticCondensation(A.CreateMonolithic(), &x, &b);
    cond_sys.PopulateBCMarkerList(block_offsets, uDirichletBCDOFs, phiDirichletBCDOFs);
    cond_sys.CreateCondensedSystem();
    cond_sys.RegularizeMatrix(1e-2);
    cond_sys.AddConstraintSystem(&B, &r);
    cond_sys.CondenseConstraintSystem();

    // Solve the condensed linear system
    auto UMF_solver = mfem::UMFPackSolver(cond_sys.StiffnessMatrix(), true);
    auto solver = mfem::SchurConstrainedSolver(cond_sys.StiffnessMatrix(), cond_sys.ConstraintMatrix(), UMF_solver);
    solver.SetConstraintRHS(cond_sys.RHSConstraintVector());
    solver.SetRelTol(1e-10);
    solver.SetAbsTol(1e-14);
    solver.SetMaxIter(10000);
    solver.SetPrintLevel(0);
    solver.Mult(cond_sys.RHSVector(), cond_sys.SolutionVector());
    //EstimateConstraintError(cond_sys);
    
    // Recover the FE solution to grid functions in each space
    cond_sys.RecoverGlobalSolution();
    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    phi_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs, 0);
    double EdgePhiSum = 0.;
    for (unsigned int jj=0; jj<LeftEdgeDirichletBCDOFs.Size(); jj++)
    {
        EdgePhiSum += phi[LeftEdgeDirichletBCDOFs[jj]];
    }
    double AveragePhiValue = EdgePhiSum / (double)LeftEdgeDirichletBCDOFs.Size();

    // Write out the results of interest
    if (II == 0)
    {
        std::ofstream File(ResultDirectory + "weak_bc_phi_value.txt");
        File << "# phi boundary value resulting from weak imposition.\n";
        File << AveragePhiValue << "\n";
        File.close();
    }
    else
    {
        std::ofstream File(ResultDirectory + "weak_bc_phi_value.txt", std::ios::app);
        File << AveragePhiValue << "\n";
        File.close();
    }

    if (II == 0 || II == 10)
    {
        std::string filename = ResultDirectory + "micromorphic_weak_bc_result_" + std::to_string(II) + ".vtk";
        std::ofstream file(filename);
        file.precision(16);
        mesh.PrintVTK(file, 0);
        u.SaveVTK(file, "u", 0);
        phi.SaveVTK(file, "phi", 0);
        file.close();
    }

    return 0;
}
