#include <fstream>
#include <string>
#include <sstream>
#include <cmath>
#include <iostream>
#include <chrono>
#include "mfem.hpp"
#include "MicromorphicIntegrator.hpp"
#include "GlobalStaticCondensation.hpp"

int main(int argc, char *argv[])
{
    // Material parameters
    double Lambda, Mu, b_1, b_2, b_3, g_1, g_2;
    double A_1, A_2, A_3, A_4, A_5, A_8, A_10, A_11, A_13, A_14, A_15;
    
    // Simulation parameters
    std::string MeshFile, ResultDirectory;    
    int II = 0;
    int BoundaryConditionType = 0;
    double uBoundaryCondition = 0.;
    double phiBoundaryCondition = 0.;

    // Parse command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-M", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-R", "--ResultDirectory", "Result Directory");
    args.AddOption(&II, "-II", "--II", "First Utility Index");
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

    auto start_fe = std::chrono::system_clock::now(); // Start the total finite element solve timer

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);
    
    auto mat_prop_fec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto mat_prop_fespace = mfem::FiniteElementSpace(&mesh, &mat_prop_fec, 1);

    auto Lambda_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto Mu_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto b_1_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto b_2_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto b_3_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto g_1_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto g_2_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_1_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_2_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_3_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_4_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_5_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_8_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_10_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_11_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_13_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_14_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A_15_gridfunc = mfem::GridFunction(&mat_prop_fespace);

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

        double Factor = 1. + (std::pow(IntPointCoords[0], 2) - IntPointCoords[0]) / 2.;

        Lambda_gridfunc[el] = Lambda * Factor;
        Mu_gridfunc[el] = Mu * Factor;
        b_1_gridfunc[el] = b_1 * Factor; 
        b_2_gridfunc[el] = b_2 * Factor; 
        b_3_gridfunc[el] = b_3 * Factor; 
        g_1_gridfunc[el] = g_1 * Factor;
        g_2_gridfunc[el] = g_2 * Factor;
        A_1_gridfunc[el] = A_1 * Factor;
        A_2_gridfunc[el] = A_2 * Factor;
        A_3_gridfunc[el] = A_3 * Factor; 
        A_4_gridfunc[el] = A_4 * Factor; 
        A_5_gridfunc[el] = A_5 * Factor; 
        A_8_gridfunc[el] = A_8 * Factor;
        A_10_gridfunc[el] = A_10 * Factor;
        A_11_gridfunc[el] = A_11 * Factor;
        A_13_gridfunc[el] = A_13 * Factor;
        A_14_gridfunc[el] = A_14 * Factor;
        A_15_gridfunc[el] = A_15 * Factor;
    }

    auto Lambda_coeff = mfem::GridFunctionCoefficient(&Lambda_gridfunc);
    auto Mu_coeff = mfem::GridFunctionCoefficient(&Mu_gridfunc);
    auto b_1_coeff = mfem::GridFunctionCoefficient(&b_1_gridfunc);
    auto b_2_coeff = mfem::GridFunctionCoefficient(&b_2_gridfunc);
    auto b_3_coeff = mfem::GridFunctionCoefficient(&b_3_gridfunc);
    auto g_1_coeff = mfem::GridFunctionCoefficient(&g_1_gridfunc);
    auto g_2_coeff = mfem::GridFunctionCoefficient(&g_2_gridfunc);
    auto A_1_coeff = mfem::GridFunctionCoefficient(&A_1_gridfunc);
    auto A_2_coeff = mfem::GridFunctionCoefficient(&A_2_gridfunc);
    auto A_3_coeff = mfem::GridFunctionCoefficient(&A_3_gridfunc);
    auto A_4_coeff = mfem::GridFunctionCoefficient(&A_4_gridfunc);
    auto A_5_coeff = mfem::GridFunctionCoefficient(&A_5_gridfunc);
    auto A_8_coeff = mfem::GridFunctionCoefficient(&A_8_gridfunc);
    auto A_10_coeff = mfem::GridFunctionCoefficient(&A_10_gridfunc);
    auto A_11_coeff = mfem::GridFunctionCoefficient(&A_11_gridfunc);
    auto A_13_coeff = mfem::GridFunctionCoefficient(&A_13_gridfunc);
    auto A_14_coeff = mfem::GridFunctionCoefficient(&A_14_gridfunc);
    auto A_15_coeff = mfem::GridFunctionCoefficient(&A_15_gridfunc);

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

    auto b3 = mfem::LinearForm(&u_space);
    mfem::Array<int> uDirichletBCDOFs, phiDirichletBCDOFs;
    mfem::Array<int> LeftEdgeDirichletBCDOFs, RightEdgeDirichletBCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1, 0}), RightEdge({0, 1, 0, 0, 0});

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

        // Set xx micro displacement gradient values for right edge
        phi_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs, 0);
        for (unsigned int jj=0; jj<LeftEdgeDirichletBCDOFs.Size(); jj++)
        {
            x.GetBlock(1)[LeftEdgeDirichletBCDOFs[jj]] = phiBoundaryCondition;
        }
        
        // Get all left edge dofs
        phi_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        phiDirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        phiDirichletBCDOFs.Sort();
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
        
        // Set micro displacement gradient values in the solution vector
        phi_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs, 0);
        for (unsigned int jj=0; jj<LeftEdgeDirichletBCDOFs.Size(); jj++)
        {
            x.GetBlock(1)[LeftEdgeDirichletBCDOFs[jj]] = phiBoundaryCondition;
        }
        phi_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
        for (unsigned int kk=0; kk<RightEdgeDirichletBCDOFs.Size(); kk++)
        {
            x.GetBlock(1)[RightEdgeDirichletBCDOFs[kk]] = phiBoundaryCondition;
        }
        
        // Get all essential dofs for left and right phi space
        phi_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        phi_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs);
        phiDirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        phiDirichletBCDOFs.Append(RightEdgeDirichletBCDOFs);
        phiDirichletBCDOFs.Sort();
    }

    auto GSC = GlobalStaticCondensation();
    GSC.AddGlobalLinearSystem(A.CreateMonolithic(), &x, &b);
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

    if (ResultDirectory == "../Results/SpeedUp/")
    {
        if (II == 0)
        {
            std::ofstream File(ResultDirectory + "UMFPACK_results.txt");
            File << "# Elapsed time for UMFPACK direct solve results.\n";
            File << elapsed_fe_time.count() << "\n";
            File.close();
        }
        else
        {
            std::ofstream File(ResultDirectory + "UMFPACK_results.txt", std::ios::app);
            File << elapsed_fe_time.count() << "\n";
            File.close();
        }
    }
    else if (ResultDirectory == "../Results/SizeEffects/")
    {
        if (BoundaryConditionType == 0)
        {  
            // Determine the average edge displacement
            u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
            double EdgeDisplacementSum = 0.;
            for (unsigned int jj=0; jj<RightEdgeDirichletBCDOFs.Size(); jj++)
            {
                EdgeDisplacementSum += u[RightEdgeDirichletBCDOFs[jj]];
            }
            double AverageEdgeDisplacement = EdgeDisplacementSum / (double)(RightEdgeDirichletBCDOFs.Size());

            // Write or append the average edge displacement to file
            if (II == 0)
            {
                std::ofstream File(ResultDirectory + "u_micromorphic.txt");
                File << "# Edge displacement for an equivalent force boundary condition.\n";
                File << AverageEdgeDisplacement << "\n";
                File.close();
            }
            else
            {
                std::ofstream File(ResultDirectory + "u_micromorphic.txt", std::ios::app);
                File << AverageEdgeDisplacement << "\n";
                File.close();
            }
        }
        else if (BoundaryConditionType == 1)
        {
            mfem::GridFunction f(&u_space);
            f = 0.;
            A.GetBlock(0,0).AddMult(u, f);
            A.GetBlock(0,1).AddMult(phi, f);

            // Get total edge force
            u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
            double TotalForce = 0.;
            for (unsigned int jj=0; jj<RightEdgeDirichletBCDOFs.Size(); jj++)
            {
                TotalForce += f[RightEdgeDirichletBCDOFs[jj]];
            }

            // Write or append total edge force to file
            if (II == 0)
            {
                std::ofstream File(ResultDirectory + "f_micromorphic.txt");
                File << "# Edge reaction force for an equivalent displacement boundary condition.\n";
                File << TotalForce << "\n";
                File.close();
            }
            else
            {
                std::ofstream File(ResultDirectory + "f_micromorphic.txt", std::ios::app);
                File << TotalForce << "\n";
                File.close();
            }
        }
    }

    return 0;
}
