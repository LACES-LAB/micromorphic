#include <fstream>
#include <string>
#include <chrono>
#include <iostream>
#include "mfem.hpp"
#include "micromorphic.hpp"
 
int main(int argc, char** argv)
{   
    // Material parameters
    double lambda, mu, b1, b2, b3, g1, g2;
    double A1, A2, A3, A4, A5, A8, A10, A11, A13, A14, A15;
    
    // Simulation paramters
    std::string MeshFile, ResultDirectory;    
    int II = 0;
    int BoundaryConditionType = 0;
    double uBoundaryCondition = 0.;
    double phiBoundaryCondition = 0.;

    // Parse command line input
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result Directory");
    args.AddOption(&II, "-idx", "--index", "Utility Index");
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
    args.AddOption(&BoundaryConditionType, "-bct", "--BoundaryConditionType", "0 (force) or 1 (equivalent displacement)");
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

    MicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProperties(lambda_coeff, mu_coeff, b1_coeff, b2_coeff, b3_coeff,
                                    g1_coeff, g2_coeff, A1_coeff, A2_coeff, A3_coeff,
                                    A4_coeff, A5_coeff, A8_coeff, A10_coeff, A11_coeff,
                                    A13_coeff, A14_coeff, A15_coeff);

    mfem::Device device("cpu"); // used for serial timing
    //mfem::Device device("cuda");
    //device.Print();

    auto start_fe = std::chrono::system_clock::now();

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

    auto x = mfem::BlockVector(block_offsets);
    auto b = mfem::BlockVector(block_offsets);

    // Used to subtract non-zero essential boundary conditions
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

    mfem::Array<int> uBCDOFs, phiBCDOFs, phi0BCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1});

    // Populate non-zero essential boundary condition values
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

    auto xForceComponent = mfem::Vector({0., uBoundaryCondition, 0., 0.});
    auto BoundaryForce = mfem::VectorArrayCoefficient(mesh.SpaceDimension());
    BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForceComponent));
    BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));

    auto f = mfem::LinearForm(&u_space);
    f.MakeRef(&u_space, b.GetBlock(0), 0);
    f.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
    f.Assemble();
    f.SyncAliasMemory(b);

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::TopLeft)); 
    a1.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a1.Assemble();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space);
    a2.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::TopRight));
    a2.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a2.Assemble();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::BottomLeft));
    a3.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a3.Assemble();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIntegrator(MicroMat, Block::BottomRight));
    a4.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a4.Assemble();

    auto A = mfem::BlockOperator(block_offsets);
    A.SetBlock(0, 0, &a1);
    A.SetBlock(0, 1, &a2);
    A.SetBlock(1, 0, &a3);
    A.SetBlock(1, 1, &a4);

    A.AddMult(negative_x, b); // Subtract non-zero essential boundary conditions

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
    solver.iterative_mode = false;
    solver.SetOperator(A_constrained);
    solver.SetPreconditioner(preconditioner);
    solver.SetKDim(100);
    solver.SetRelTol(1e-6); // Tolerances are kept relatively large due to inappropriate boundary conditions
    solver.SetAbsTol(1e-8);
    solver.SetMaxIter(8000); // The problem is very ill conditioned and requires a large number of iterations
    solver.SetPrintLevel(0);
    solver.Mult(b, x);
    
    if (device.IsEnabled()) {x.HostRead();}
    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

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
