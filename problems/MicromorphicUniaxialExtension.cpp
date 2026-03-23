#include <fstream>
#include <string>
#include <iostream>
#include <chrono>
#include "mfem.hpp"
#include "micromorphic.hpp"

int main(int argc, char *argv[])
{
    // Material parameters
    double lambda, mu, b1, b2, b3, g1, g2;
    double A1, A2, A3, A4, A5, A8, A10, A11, A13, A14, A15;
    
    // Simulation parameters
    std::string MeshFile, ResultFile;    
    
    // Boundary Condition information
    int BCType = 0;
    double f_bdr = 0., u_bdr = 0., phi_bdr = 0.;

    // Parse command line input
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh file");
    args.AddOption(&ResultFile, "-rd", "--ResultFile", "Result file");
    args.AddOption(&lambda, "-lambda", "--lambda", "lambda");
    args.AddOption(&mu, "-mu", "--mu", "mu");
    args.AddOption(&b1, "-b1", "--b1", "b1");
    args.AddOption(&b2, "-b2", "--b2", "b2");
    args.AddOption(&b3, "-b3", "--b3", "b3");
    args.AddOption(&g1, "-g1", "--g1", "g1");
    args.AddOption(&g2, "-g2", "--g2", "g2");
    args.AddOption(&A1, "-A1", "--A1", "A1");
    args.AddOption(&A2, "-A2", "--A2", "A2");
    args.AddOption(&A3, "-A3", "--A3", "A3");
    args.AddOption(&A4, "-A4", "--A4", "A4");
    args.AddOption(&A5, "-A5", "--A5", "A5");
    args.AddOption(&A8, "-A8", "--A8", "A8");
    args.AddOption(&A10, "-A10", "--A10", "A10");
    args.AddOption(&A11, "-A11", "--A11", "A11");
    args.AddOption(&A13, "-A13", "--A13", "A13");
    args.AddOption(&A14, "-A14", "--A14", "A14");
    args.AddOption(&A15, "-A15", "--A15", "A15");
    args.AddOption(&BCType, "-b", "--BCType", "Boundary condition type");
    args.AddOption(&u_bdr, "-u", "--Displacement", "Displacement boundary condition");
    args.AddOption(&f_bdr, "-f", "--Force", "Force boundary condition");
    args.AddOption(&phi_bdr, "-phi_bdr", "--MicroDisplacementGradient", 
                        "Micro displacement gradient boundary condition");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    MFEM_VERIFY(BCType == 0 || BCType == 1, "BCType must be 0 (force) or 1 (displacement).");

    auto start_fe = std::chrono::system_clock::now(); // Start the total finite element solve timer

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);
    
    auto lambda_coeff = mfem::ConstantCoefficient(lambda);
    auto mu_coeff = mfem::ConstantCoefficient(mu);
    auto b1_coeff = mfem::ConstantCoefficient(b1);
    auto b2_coeff = mfem::ConstantCoefficient(b2);
    auto b3_coeff = mfem::ConstantCoefficient(b3);
    auto g1_coeff = mfem::ConstantCoefficient(g1);
    auto g2_coeff = mfem::ConstantCoefficient(g2);
    auto A1_coeff = mfem::ConstantCoefficient(A1);
    auto A2_coeff = mfem::ConstantCoefficient(A2);
    auto A3_coeff = mfem::ConstantCoefficient(A3);
    auto A4_coeff = mfem::ConstantCoefficient(A4);
    auto A5_coeff = mfem::ConstantCoefficient(A5);
    auto A8_coeff = mfem::ConstantCoefficient(A8);
    auto A10_coeff = mfem::ConstantCoefficient(A10);
    auto A11_coeff = mfem::ConstantCoefficient(A11);
    auto A13_coeff = mfem::ConstantCoefficient(A13);
    auto A14_coeff = mfem::ConstantCoefficient(A14);
    auto A15_coeff = mfem::ConstantCoefficient(A15);

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProps(lambda_coeff, mu_coeff, b1_coeff, b2_coeff, b3_coeff,
                                g1_coeff, g2_coeff, A1_coeff, A2_coeff, A3_coeff,
                                A4_coeff, A5_coeff, A8_coeff, A10_coeff, A11_coeff,
                                A13_coeff, A14_coeff, A15_coeff);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x.GetBlock(0) = 0.;
    x.GetBlock(1) = 0.;
    x.SyncFromBlocks();
    x.SyncToBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b.GetBlock(0) = 0.;
    b.GetBlock(1) = 0.;
    b.SyncFromBlocks();
    b.SyncToBlocks();
    
    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::BottomRight));
    a4.Assemble();
    a4.Finalize();

    auto A = mfem::BlockMatrix(block_offsets);
    A.SetBlock(0, 0, &(a1.SpMat()));
    A.SetBlock(0, 1, &(a2.SpMat()));
    A.SetBlock(1, 0, &(a3.SpMat()));
    A.SetBlock(1, 1, &(a4.SpMat()));
    A.Finalize();

    auto f = mfem::LinearForm(&u_space);

    mfem::Array<int> uDirichletBCDOFs, phiDirichletBCDOFs; // Global
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0, 0}), RightEdge({0, 1, 0, 0, 0, 0});
    mfem::Array<int> BCDOFs1, BCDOFs2, BCDOFs3, BCDOFs4; // Aux. arrays
    mfem::Array<int> LeftAndRightEdge({0, 1, 0, 1, 0, 0});

    if (BCType == 0)
    {   
        // Set the non-zero displacement values in the solution vector
        u_space.GetEssentialTrueDofs(RightEdge, BCDOFs1, 0);
        for (int i=0; i<BCDOFs1.Size(); i++) {x.GetBlock(0)[BCDOFs1[i]] = u_bdr;}  
        
        // Get all essential dofs for left and right edges in u space
        u_space.GetEssentialTrueDofs(LeftAndRightEdge, BCDOFs2);
        uDirichletBCDOFs.Append(BCDOFs2);

        // Set the non-zero phi components
        phi_space.GetEssentialTrueDofs(LeftAndRightEdge, BCDOFs3, 0);
        for (int i=0; i<BCDOFs3.Size(); i++) {x.GetBlock(1)[BCDOFs3[i]] = phi_bdr;}

        // Get all essential dofs for left and right phi space
        phi_space.GetEssentialTrueDofs(LeftAndRightEdge, BCDOFs4);
        phiDirichletBCDOFs.Append(BCDOFs4);
    }
    else if (BCType == 1)
    {  
        // Get all essential dofs
        u_space.GetEssentialTrueDofs(LeftEdge, BCDOFs1);
        uDirichletBCDOFs.Append(BCDOFs1);
        
        // Assemble the right hand side top block
        f.Update(&u_space, b.GetBlock(0), 0);
        auto xForce = mfem::Vector({0., f_bdr, 0., 0., 0., 0.});
        auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
        BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForce));
        BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));
        f.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
        f.Assemble();
        f.SyncAliasMemory(b);

        // Set nonzero phiBCDofs
        phi_space.GetEssentialTrueDofs(LeftEdge, BCDOFs3, 0);
        for (int i=0; i<BCDOFs3.Size(); i++) {x.GetBlock(1)[BCDOFs3[i]] = phi_bdr;}

        // Get all left edge phi dofs
        phi_space.GetEssentialTrueDofs(LeftEdge, BCDOFs2);
        phiDirichletBCDOFs.Append(BCDOFs2);
    }

    auto GSC = GlobalStaticCondensation();
    GSC.AddGlobalLinearSystem(A.CreateMonolithic(), &x, &b, true);
    GSC.AddBlockOffsets(block_offsets);
    GSC.AddBoundaryConditionVDofs(uDirichletBCDOFs, 0);
    GSC.AddBoundaryConditionVDofs(phiDirichletBCDOFs, 1);
    GSC.CondenseGlobalLinearSystem();

    auto UMF = mfem::UMFPackSolver(GSC.GetStiffnessMatrix(), true);
    UMF.Mult(GSC.GetRightHandSideVector(), GSC.GetSolutionVector());
    GSC.RecoverGlobalSolution();

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto end_fe = std::chrono::system_clock::now(); // End the finite element solve timer 
    std::chrono::duration<double> elapsed_fe_time = end_fe - start_fe;

    mfem::out << "Total elapsed solve time: " << elapsed_fe_time.count() << "\n";

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    file.close();

    return 0;
}
