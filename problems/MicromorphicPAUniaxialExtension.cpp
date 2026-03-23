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
    std::string MeshFile, ResultFile;    
    
    // Boundary condition info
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

    auto f = mfem::LinearForm(&u_space);

    mfem::Array<int> uDirichletBCDOFs, phiDirichletBCDOFs; // Global
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0, 0}), RightEdge({0, 1, 0, 0, 0, 0});
    mfem::Array<int> BCDOFs1, BCDOFs2, BCDOFs3, BCDOFs4; // Aux. arrays
    mfem::Array<int> LeftAndRightEdge({0, 1, 0, 1, 0, 0});
   
    if (device.IsEnabled())
    {
        x.HostReadWrite();
        negative_x.HostReadWrite();
    }

    if (BCType == 0)
    {   
        // Set the non-zero displacement values in the solution vector
        u_space.GetEssentialTrueDofs(RightEdge, BCDOFs1, 0);
        for (int i=0; i<BCDOFs1.Size(); i++)
        {
            x.GetBlock(0)[BCDOFs1[i]] = u_bdr;
            negative_x.GetBlock(0)[BCDOFs1[i]] = -u_bdr;
        }  
        
        // Get all essential dofs for left and right edges in u space
        u_space.GetEssentialTrueDofs(LeftAndRightEdge, BCDOFs2);
        uDirichletBCDOFs.Append(BCDOFs2);

        // Set the non-zero phi components
        phi_space.GetEssentialTrueDofs(LeftAndRightEdge, BCDOFs3, 0);
        for (int i=0; i<BCDOFs3.Size(); i++)
        {
            x.GetBlock(1)[BCDOFs3[i]] = phi_bdr;
            negative_x.GetBlock(1)[BCDOFs3[i]] = -phi_bdr;
        }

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
        for (int i=0; i<BCDOFs3.Size(); i++)
        {
            x.GetBlock(1)[BCDOFs3[i]] = phi_bdr;
            negative_x.GetBlock(1)[BCDOFs3[i]] = -phi_bdr;
        }

        // Get all left edge phi dofs
        phi_space.GetEssentialTrueDofs(LeftEdge, BCDOFs2);
        phiDirichletBCDOFs.Append(BCDOFs2);
    }

    x.SyncFromBlocks();
    negative_x.SyncFromBlocks();

    mfem::Array<int> GlobalDirichletBCDOFs(uDirichletBCDOFs.Size() + phiDirichletBCDOFs.Size());
    int offset = uDirichletBCDOFs.Size();
    int u_size = u_space.GetVSize();
    for (int i=0; i<uDirichletBCDOFs.Size(); i++) {GlobalDirichletBCDOFs[i] = uDirichletBCDOFs[i];}
    for (int i=0; i<phiDirichletBCDOFs.Size(); i++) {GlobalDirichletBCDOFs[i + offset] = u_size + phiDirichletBCDOFs[i];}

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

    if (device.IsEnabled()) {b.HostReadWrite();}

    // Reset boundary condition values in RHS vector for the constrained operator
    // The looping here only works because of how the dofs are retrieved above
    
    for (int i=0; i<uDirichletBCDOFs.Size(); i++) 
    {
        b.GetBlock(0)[uDirichletBCDOFs[i]] = 0.;
    }
    
    for (int i=0; i<phiDirichletBCDOFs.Size(); i++) 
    {
        b.GetBlock(1)[phiDirichletBCDOFs[i]] = 0.;
    }
    
    for (int i=0; i<BCDOFs3.Size(); i++)
    {
        b.GetBlock(1)[BCDOFs3[i]] = phi_bdr;
    }
    
    if (BCType == 0)
    {
        for (int i=0; i<BCDOFs1.Size(); i++) 
        {
            b.GetBlock(0)[BCDOFs1[i]] = u_bdr;
        }   
    }
    
    b.SyncFromBlocks();

    // Create a constrained representation of the block operator
    mfem::ConstrainedOperator a1_constrained(&a1, uDirichletBCDOFs);
    mfem::RectangularConstrainedOperator a2_constrained(&a2, phiDirichletBCDOFs, uDirichletBCDOFs);
    mfem::RectangularConstrainedOperator a3_constrained(&a3, uDirichletBCDOFs, phiDirichletBCDOFs);
    mfem::ConstrainedOperator a4_constrained(&a4, phiDirichletBCDOFs);
    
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

    for (int i=0; i<a1_diag.Size(); i++) {GlobalDiag[i] = a1_diag[i];}
    for (int i=0; i<a4_diag.Size(); i++) {GlobalDiag[i+block_offsets[1]] = a4_diag[i];}
    
    auto preconditioner = mfem::OperatorJacobiSmoother(GlobalDiag, GlobalDirichletBCDOFs, 1.);
    auto solver = mfem::GMRESSolver();
    solver.iterative_mode = false;
    solver.SetOperator(A_constrained);
    solver.SetPreconditioner(preconditioner);
    solver.SetKDim(100);
    solver.SetRelTol(1e-10);
    solver.SetAbsTol(1e-8);
    solver.SetMaxIter(4000);
    solver.SetPrintLevel(0);
    solver.Mult(b, x);
    
    if (device.IsEnabled()) {x.HostRead();}
    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto end_fe = std::chrono::system_clock::now();
    std::chrono::duration<double> elapsed_fe_time = end_fe - start_fe;

    mfem::out << "Total elapsed PA solve time: " << elapsed_fe_time.count() << "\n";

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    file.close();

    return 0;
}
