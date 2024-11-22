#include <iostream>
#include <fstream>
#include <string>
#include "mfem.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "MicromorphicIntegrator.hpp"
#include "GlobalStaticCondensation.hpp"
#include "PosDefMicromorphicMatProps.hpp"

int main(int argc, char *argv[])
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
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisp(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDispGrad(phi_exact);

    PopulateDispBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateMicroDefBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    PopulateF(&u_space, Lambda, Mu, b_1, b_2, b_3, g_1, g_2, b.GetBlock(0));
    PopulateM(&phi_space, b_1, b_2, b_3, g_1, g_2, A_1, A_2, A_3, A_4, 
                A_5, A_8, A_10, A_11, A_13, A_14, A_15, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIntegrator(Lambda_coeff, Mu_coeff, b_1_coeff, b_2_coeff, 
                                                        b_3_coeff, g_1_coeff, g_2_coeff, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIntegrator(b_1_coeff, b_2_coeff, b_3_coeff, 
                                                        g_1_coeff, g_2_coeff, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIntegrator(b_1_coeff, b_2_coeff, b_3_coeff, 
                                                        g_1_coeff, g_2_coeff, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIntegrator(b_1_coeff, b_2_coeff, b_3_coeff, A_1_coeff, 
                                                        A_2_coeff, A_3_coeff, A_4_coeff, A_5_coeff, 
                                                        A_8_coeff, A_10_coeff, A_11_coeff, A_13_coeff, 
                                                        A_14_coeff, A_15_coeff, Block::BottomRight));
    a4.Assemble();
    a4.Finalize();

    auto A = mfem::BlockMatrix(block_offsets);
    A.SetBlock(0, 0, &(a1.SpMat()));
    A.SetBlock(0, 1, &(a2.SpMat()));
    A.SetBlock(1, 0, &(a3.SpMat()));
    A.SetBlock(1, 1, &(a4.SpMat()));
    A.Finalize();

    auto GSC = GlobalStaticCondensation();
    GSC.AddGlobalLinearSystem(A.CreateMonolithic(), &x, &b);
    GSC.AddBlockOffsets(block_offsets);
    GSC.AddBoundaryConditionVDofs(uDirichletBCDOFs, 0);
    GSC.AddBoundaryConditionVDofs(phiDirichletBCDOFs, 1);
    GSC.CondenseGlobalLinearSystem();

    auto UMF = mfem::UMFPackSolver(GSC.GetStiffnessMatrix(), true);
    UMF.Mult(GSC.GetRightHandSideVector(), GSC.GetSolutionVector());
    GSC.RecoverGlobalSolution();

    auto u_error = mfem::GridFunction(&u_space);
    auto phi_error = mfem::GridFunction(&phi_space);

    for (int ii=0; ii<u_space.GetVSize(); ii++) {u_error[ii] = x.GetBlock(0)[ii] - u_exact[ii];}
    for (int ii=0; ii<phi_space.GetVSize(); ii++) {phi_error[ii] = x.GetBlock(1)[ii] - phi_exact[ii];}

    std::ofstream file("../Results/MethodOfManufacturedSolutions/micromorphic_error.vtk");
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u_error.SaveVTK(file, "u_error", 0);
    phi_error.SaveVTK(file, "phi_error", 0);

    return 0;
}
