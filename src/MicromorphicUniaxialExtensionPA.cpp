#include <fstream>
#include <string>
#include "mfem.hpp"
#include "MicromorphicIntegrator.hpp"
#include <chrono>
#include <iostream>
 
int main(int argc, char** argv)
{   
    // Material parameters
    double Lambda, Mu, b_1, b_2, b_3, g_1, g_2;
    double A_1, A_2, A_3, A_4, A_5, A_8, A_10, A_11, A_13, A_14, A_15;
    
    // Simulation options
    std::string MeshFile, ResultDirectory;    
    int II = 0, JJ = 0;
    int BoundaryConditionType = 0;
    double uBoundaryCondition = 0.;
    double phiBoundaryCondition = 0.;

    // Parse options from command line input
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-M", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-R", "--ResultDirectory", "Result Directory");
    args.AddOption(&II, "-II", "--II", "First Loop Index");
    args.AddOption(&JJ, "-JJ", "--JJ", "Second Loop Index");
    args.AddOption(&Lambda, "-Lambda", "--Lambda", "Lambda");
    args.AddOption(&Mu, "-Mu", "--Mu", "Mu");
    args.AddOption(&b_1, "-b_1", "--b_1", "b_1");
    args.AddOption(&b_2, "-b_2", "--b_2", "b_2");
    args.AddOption(&b_3, "-b_3", "--b_3", "b_3");
    args.AddOption(&g_1, "-g_1", "--g_1", "g_1");
    args.AddOption(&g_2, "-g_2", "--g_2", "g_2");
    args.AddOption(&A_1, "-A_1", "--A_1", "A_1");
    args.AddOption(&A_2, "-A_2", "--A_2", "A_2");
    args.AddOption(&A_3, "-A_3", "--A_3", "A_3");
    args.AddOption(&A_4, "-A_4", "--A_4", "A_4");
    args.AddOption(&A_5, "-A_5", "--A_5", "A_5");
    args.AddOption(&A_8, "-A_8", "--A_8", "A_8");
    args.AddOption(&A_10, "-A_10", "--A_10", "A_10");
    args.AddOption(&A_11, "-A_11", "--A_11", "A_11");
    args.AddOption(&A_13, "-A_13", "--A_13", "A_13");
    args.AddOption(&A_14, "-A_14", "--A_14", "A_14");
    args.AddOption(&A_15, "-A_15", "--A_15", "A_15");
    args.AddOption(&BoundaryConditionType, "-BCT", "--BoundaryConditionType", "0 (force) or 1 (equivalent displacement)");
    args.AddOption(&uBoundaryCondition, "-uBC", "--uBoundaryCondition", "Boundary condition (force or displacement) value");
    args.AddOption(&phiBoundaryCondition, "-phiBC", "--phiBoundaryCondition", "Boundary condition for micro displacement gradient");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    MFEM_VERIFY(BoundaryConditionType == 0 || BoundaryConditionType == 1, 
        "BoundaryConditionType must be 0 (force) or 1 (displacement).");

    auto Lambda_coeff = mfem::ConstantCoefficient(Lambda);
    auto Mu_coeff = mfem::ConstantCoefficient(Mu);
    auto b_1_coeff = mfem::ConstantCoefficient(b_1);
    auto b_2_coeff = mfem::ConstantCoefficient(b_2);
    auto b_3_coeff = mfem::ConstantCoefficient(b_3);
    auto g_1_coeff = mfem::ConstantCoefficient(g_1);
    auto g_2_coeff = mfem::ConstantCoefficient(g_2);
    auto A_1_coeff = mfem::ConstantCoefficient(A_1);
    auto A_2_coeff = mfem::ConstantCoefficient(A_2);
    auto A_3_coeff = mfem::ConstantCoefficient(A_3);
    auto A_4_coeff = mfem::ConstantCoefficient(A_4);
    auto A_5_coeff = mfem::ConstantCoefficient(A_5);
    auto A_8_coeff = mfem::ConstantCoefficient(A_8);
    auto A_10_coeff = mfem::ConstantCoefficient(A_10);
    auto A_11_coeff = mfem::ConstantCoefficient(A_11);
    auto A_13_coeff = mfem::ConstantCoefficient(A_13);
    auto A_14_coeff = mfem::ConstantCoefficient(A_14);
    auto A_15_coeff = mfem::ConstantCoefficient(A_15);

    // Tell MFEM about the device (GPU)
    mfem::Device device("cpu"); // used for serial timing
    //mfem::Device device("cuda");
    //device.Print();

    // Start the total finite element solve timer
    auto start_fe = std::chrono::system_clock::now();

    // Create mesh from file and finite element spaces 
    auto mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);
    
    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    // Initialize solution, RHS, and aux vectors
    auto x = mfem::BlockVector(block_offsets);
    auto b = mfem::BlockVector(block_offsets);
    auto negative_x = mfem::BlockVector(block_offsets);

    if (device.IsEnabled())
    {
        x.UseDevice(true);
        b.UseDevice(true);
        negative_x.UseDevice(true);
    }

    x.GetBlock(0) = 0.;
    x.GetBlock(1) = 0.;
    x.SyncFromBlocks();
    b.GetBlock(0) = 0.;
    b.GetBlock(1) = 0.;
    b.SyncFromBlocks();
    negative_x.GetBlock(0) = 0.;
    negative_x.GetBlock(1) = 0.;
    negative_x.SyncFromBlocks();

    // Arrays for boundary conditions
    mfem::Array<int> uBCDOFs, phiBCDOFs, phi0BCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0});

    // Populate solution vector with non-zero essential boundary condition values
    phi_space.GetEssentialTrueDofs(LeftEdge, phi0BCDOFs, 0);
    if (device.IsEnabled())
    {
        x.HostReadWrite();
        negative_x.HostReadWrite();
    }
    for (int ii=0; ii<phi0BCDOFs.Size(); ii++)
    {
        x.GetBlock(1)[phi0BCDOFs[ii]] = phiBoundaryCondition;
        negative_x.GetBlock(1)[phi0BCDOFs[ii]] = -phiBoundaryCondition;
    }
    x.SyncFromBlocks();
    negative_x.SyncFromBlocks();
   
    // Create a global array of essential boundary condition dofs
    u_space.GetEssentialTrueDofs(LeftEdge, uBCDOFs);
    phi_space.GetEssentialTrueDofs(LeftEdge, phiBCDOFs);

    mfem::Array<int> GlobalBCDOFs(uBCDOFs.Size() + phiBCDOFs.Size());
    int offset = uBCDOFs.Size();
    int u_size = u_space.GetVSize();
    for (int ii=0; ii<uBCDOFs.Size(); ii++) {GlobalBCDOFs[ii] = uBCDOFs[ii];}
    for (int ii=0; ii<phiBCDOFs.Size(); ii++) {GlobalBCDOFs[ii + offset] = u_size + phiBCDOFs[ii];}

    // Assemble the right edge force boundary condition on the host
    auto xForceComponent = mfem::Vector({0., uBoundaryCondition, 0., 0., 0.});
    auto BoundaryForce = mfem::VectorArrayCoefficient(mesh.SpaceDimension());
    BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForceComponent));
    BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));

    auto b3 = mfem::LinearForm(&u_space);
    b3.MakeRef(&u_space, b.GetBlock(0), 0);
    b3.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
    b3.Assemble();
    b3.SyncAliasMemory(b);

    // Create global block operator representation
    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIntegrator(Lambda_coeff, Mu_coeff, b_1_coeff, b_2_coeff, 
                                                        b_3_coeff, g_1_coeff, g_2_coeff, Block::TopLeft)); 
    a1.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a1.Assemble();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space);
    a2.AddDomainIntegrator(new MicromorphicIntegrator(b_1_coeff, b_2_coeff, b_3_coeff, 
                                                        g_1_coeff, g_2_coeff, Block::TopRight));
    a2.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a2.Assemble();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIntegrator(b_1_coeff, b_2_coeff, b_3_coeff, 
                                                        g_1_coeff, g_2_coeff, Block::BottomLeft));
    a3.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a3.Assemble();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIntegrator(b_1_coeff, b_2_coeff, b_3_coeff, A_1_coeff, 
                                                        A_2_coeff, A_3_coeff, A_4_coeff, A_5_coeff, 
                                                        A_8_coeff, A_10_coeff, A_11_coeff, A_13_coeff, 
                                                        A_14_coeff, A_15_coeff, Block::BottomRight));
    a4.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a4.Assemble();

    auto A = mfem::BlockOperator(block_offsets);
    A.SetBlock(0, 0, &a1);
    A.SetBlock(0, 1, &a2);
    A.SetBlock(1, 0, &a3);
    A.SetBlock(1, 1, &a4);

    // Subtract non-zero essential boundary conditions
    A.AddMult(negative_x, b); 

    // Reset boundary condition values in RHS vector for the constrained operator
    if (device.IsEnabled()) {b.HostReadWrite();}
    for (int ii=0; ii<uBCDOFs.Size(); ii++) {b.GetBlock(0)[uBCDOFs[ii]] = 0.;}
    for (int ii=0; ii<phiBCDOFs.Size(); ii++) {b.GetBlock(1)[phiBCDOFs[ii]] = 0.;}
    for (int ii=0; ii<phi0BCDOFs.Size(); ii++) {b.GetBlock(1)[phi0BCDOFs[ii]] = phiBoundaryCondition;}
    b.SyncFromBlocks();

    // Create a constrained representation of the block operator
    mfem::ConstrainedOperator a1_constrained(&a1, uBCDOFs);
    mfem::RectangularConstrainedOperator a2_constrained(&a2, phiBCDOFs, uBCDOFs);
    mfem::RectangularConstrainedOperator a3_constrained(&a3, uBCDOFs, phiBCDOFs);
    mfem::ConstrainedOperator a4_constrained(&a4, phiBCDOFs);
    
    auto A_constrained = mfem::BlockOperator(block_offsets);
    A_constrained.SetBlock(0, 0, &a1_constrained);
    A_constrained.SetBlock(0, 1, &a2_constrained);
    A_constrained.SetBlock(1, 0, &a3_constrained);
    A_constrained.SetBlock(1, 1, &a4_constrained);

    // Assemble the global diagonal for the preconditioner
    auto a1_diag = mfem::Vector(u_space.GetVSize());
    auto a4_diag = mfem::Vector(phi_space.GetVSize());
    auto GlobalDiag = mfem::Vector(block_offsets[2]);

    if (device.IsEnabled())
    {
        a1_diag.UseDevice(true);
        a4_diag.UseDevice(true);
        GlobalDiag.UseDevice(true);
    }

    a1.AssembleDiagonal(a1_diag);
    a4.AssembleDiagonal(a4_diag);

    if (device.IsEnabled())
    { 
        a1_diag.HostRead();
        a4_diag.HostRead();
    }

    for (int ii=0; ii<a1_diag.Size(); ii++) {GlobalDiag[ii] = a1_diag[ii];}
    for (int ii=0; ii<a4_diag.Size(); ii++) {GlobalDiag[ii+block_offsets[1]] = a4_diag[ii];}
    
    auto preconditioner = mfem::OperatorJacobiSmoother(GlobalDiag, GlobalBCDOFs, 1.0);
    auto solver = mfem::GMRESSolver();
    solver.SetOperator(A_constrained);
    solver.SetKDim(100);
    solver.SetPreconditioner(preconditioner);
    solver.iterative_mode = false;
    solver.SetRelTol(1e-8);
    solver.SetAbsTol(1e-12);
    solver.SetMaxIter(12000); // The problem is very ill conditioned and requires a large number of iterations
    solver.SetPrintLevel(0);
    solver.Mult(b, x);
    
    // Create gridfunctions of the solution
    if (device.IsEnabled()) {x.HostRead();}
    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    // End the finite element solve timer and print elapsed time
    auto end_fe = std::chrono::system_clock::now();
    std::chrono::duration<double> elapsed_fe_time = end_fe - start_fe;

    if (device.IsEnabled())
    {
        if (II == 0)
        {
            std::ofstream File(ResultDirectory + "CUDA_PA_results.txt");
            File << "# Elapsed time for GPU-accelerated partial assembly results.\n";
            File << elapsed_fe_time.count() << "\n";
            File.close();
        }
        else
        {
            std::ofstream File(ResultDirectory + "CUDA_PA_results.txt", std::ios::app);
            File << elapsed_fe_time.count() << "\n";
            File.close();
        }
    }
    else 
    {
        if (II == 0)
        {
            std::ofstream File(ResultDirectory + "Serial_PA_results.txt");
            File << "# Elapsed time for serial partial assembly results.\n";
            File << elapsed_fe_time.count() << "\n";
            File.close();
        }
        else
        {
            std::ofstream File(ResultDirectory + "Serial_PA_results.txt", std::ios::app);
            File << elapsed_fe_time.count() << "\n";
            File.close();
        }
    }

    if (II == 0)
    {
        std::ofstream File(ResultDirectory + "DOF.txt");
        File << "# Number of DOF.\n";
        File << block_offsets[2] << "\n";
        File.close();
    }
    else
    {
        std::ofstream File(ResultDirectory + "DOF.txt", std::ios::app);
        File << block_offsets[2] << "\n";
        File.close();
    }
    
    return 0;
}
