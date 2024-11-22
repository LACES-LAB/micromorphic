#include <iostream>
#include <fstream>
#include <string>
#include "mfem.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "MicromorphicIntegrator.hpp"
#include "PosDefMicromorphicMatProps.hpp"
 
int main(int argc, char** argv)
{   
    double Lambda = 100.;
    double Mu = 200.; 
    double b_1 = 100.; 
    double b_2 = 200.; 
    double b_3 = 160.; 
    double g_1 = 50.; 
    double g_2 = 100.;
    double A_1 = 10.; 
    double A_2 = 10.; 
    double A_3 = 10.; 
    double A_4 = 40.; 
    double A_5 = 10.; 
    double A_8 = 10.; 
    double A_10 = 80.; 
    double A_11 = 20.; 
    double A_13 = 20.; 
    double A_14 = 20.; 
    double A_15 = 20.; 

    CheckMicromorphicMatProps(Lambda, Mu, b_1, b_2, b_3, g_1, g_2,
                                A_1, A_2, A_3, A_4, A_5, A_8, A_10,
                                A_11, A_13, A_14, A_15);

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

    mfem::Device device("cpu");
    //mfem::Device device("cuda");
    //device.Print();

    std::string MeshFile = "../Meshes/UnitSquare_6.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 5th order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(5, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 4th order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(4, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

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

    mfem::Array<int> uBCDOFs, phiBCDOFs, BoundaryFlags({1,1,1,1});
    mfem::Array<int> GlobalBCDOFs(uBCDOFs.Size() + phiBCDOFs.Size());
    int offset = uBCDOFs.Size();
    int u_size = u_space.GetVSize();
    u_space.GetEssentialTrueDofs(BoundaryFlags, uBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisp(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDispGrad(phi_exact);

    PopulateDispBoundaryVals(u_exact, uBCDOFs, x.GetBlock(0));
    PopulateMicroDefBoundaryVals(phi_exact, phiBCDOFs, x.GetBlock(1));

    for (int ii=0; ii<block_offsets[2]; ii++) {negative_x[ii] = -x[ii];}
    x.SyncFromBlocks();
    if (device.IsEnabled()) {x.ReadWrite();}
    negative_x.SyncFromBlocks();
    if (device.IsEnabled()) {negative_x.ReadWrite();}

    PopulateF(&u_space, Lambda, Mu, b_1, b_2, b_3, g_1, g_2, b.GetBlock(0));
    PopulateM(&phi_space, b_1, b_2, b_3, g_1, g_2, A_1, A_2, A_3, A_4, 
                A_5, A_8, A_10, A_11, A_13, A_14, A_15, b.GetBlock(1));
    b.SyncFromBlocks();
    if (device.IsEnabled()) {b.ReadWrite();}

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

    A.AddMult(negative_x, b); // Subtract essential boundary conditions

    // Essential boundary conditions have to be reset
    if (device.IsEnabled()) {x.HostReadWrite(); b.HostReadWrite();}
    for (int ii=0; ii<uBCDOFs.Size(); ii++) {b.GetBlock(0)[uBCDOFs[ii]] = x.GetBlock(0)[uBCDOFs[ii]];}
    for (int ii=0; ii<phiBCDOFs.Size(); ii++) {b.GetBlock(1)[phiBCDOFs[ii]] = x.GetBlock(1)[phiBCDOFs[ii]];}
    b.SyncFromBlocks();

    mfem::ConstrainedOperator a1_constrained(&a1, uBCDOFs);
    mfem::RectangularConstrainedOperator a2_constrained(&a2, phiBCDOFs, uBCDOFs);
    mfem::RectangularConstrainedOperator a3_constrained(&a3, uBCDOFs, phiBCDOFs);
    mfem::ConstrainedOperator a4_constrained(&a4, phiBCDOFs);

    auto A_constrained = mfem::BlockOperator(block_offsets);
    A_constrained.SetBlock(0, 0, &a1_constrained);
    A_constrained.SetBlock(0, 1, &a2_constrained);
    A_constrained.SetBlock(1, 0, &a3_constrained);
    A_constrained.SetBlock(1, 1, &a4_constrained);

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
    solver.SetRelTol(1e-14);
    solver.SetAbsTol(1e-18);
    solver.SetMaxIter(12000);
    solver.SetPrintLevel(0);
    solver.Mult(b, x);

    if (device.IsEnabled()) {x.HostRead();}
    auto u_error = mfem::GridFunction(&u_space);
    auto phi_error = mfem::GridFunction(&phi_space);

    for (int ii=0; ii<u_space.GetVSize(); ii++) {u_error[ii] = x.GetBlock(0)[ii] - u_exact[ii];}
    for (int ii=0; ii<phi_space.GetVSize(); ii++) {phi_error[ii] = x.GetBlock(1)[ii] - phi_exact[ii];}

    std::ofstream file("../Results/MethodOfManufacturedSolutions/micromorphicPA_error.vtk");
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u_error.SaveVTK(file, "u_error", 0);
    phi_error.SaveVTK(file, "phi_error", 0);

    return 0;
}
