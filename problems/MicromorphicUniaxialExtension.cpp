#include <fstream>
#include <string>
#include <sstream>
#include <cmath>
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
    std::string MeshFile, ResultDirectory;    
    int II = 0;
    int BoundaryConditionType = 0;
    double uBoundaryCondition = 0.;
    double phiBoundaryCondition = 0.;

    // Parse command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result Directory");
    args.AddOption(&II, "-index", "--index", "Utility Index");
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

    auto start_fe = std::chrono::system_clock::now(); // Start the total finite element solve timer

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);
    
    auto mat_prop_fec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto mat_prop_fespace = mfem::FiniteElementSpace(&mesh, &mat_prop_fec, 1);

    auto lambda_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto mu_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto b1_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto b2_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto b3_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto g1_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto g2_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A1_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A2_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A3_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A4_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A5_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A8_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A10_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A11_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A13_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A14_gridfunc = mfem::GridFunction(&mat_prop_fespace);
    auto A15_gridfunc = mfem::GridFunction(&mat_prop_fespace);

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

        lambda_gridfunc[el] = lambda * Factor;
        mu_gridfunc[el] = mu * Factor;
        b1_gridfunc[el] = b1 * Factor; 
        b2_gridfunc[el] = b2 * Factor; 
        b3_gridfunc[el] = b3 * Factor; 
        g1_gridfunc[el] = g1 * Factor;
        g2_gridfunc[el] = g2 * Factor;
        A1_gridfunc[el] = A1 * Factor;
        A2_gridfunc[el] = A2 * Factor;
        A3_gridfunc[el] = A3 * Factor; 
        A4_gridfunc[el] = A4 * Factor; 
        A5_gridfunc[el] = A5 * Factor; 
        A8_gridfunc[el] = A8 * Factor;
        A10_gridfunc[el] = A10 * Factor;
        A11_gridfunc[el] = A11 * Factor;
        A13_gridfunc[el] = A13 * Factor;
        A14_gridfunc[el] = A14 * Factor;
        A15_gridfunc[el] = A15 * Factor;
    }

    auto lambda_coeff = mfem::GridFunctionCoefficient(&lambda_gridfunc);
    auto mu_coeff = mfem::GridFunctionCoefficient(&mu_gridfunc);
    auto b1_coeff = mfem::GridFunctionCoefficient(&b1_gridfunc);
    auto b2_coeff = mfem::GridFunctionCoefficient(&b2_gridfunc);
    auto b3_coeff = mfem::GridFunctionCoefficient(&b3_gridfunc);
    auto g1_coeff = mfem::GridFunctionCoefficient(&g1_gridfunc);
    auto g2_coeff = mfem::GridFunctionCoefficient(&g2_gridfunc);
    auto A1_coeff = mfem::GridFunctionCoefficient(&A1_gridfunc);
    auto A2_coeff = mfem::GridFunctionCoefficient(&A2_gridfunc);
    auto A3_coeff = mfem::GridFunctionCoefficient(&A3_gridfunc);
    auto A4_coeff = mfem::GridFunctionCoefficient(&A4_gridfunc);
    auto A5_coeff = mfem::GridFunctionCoefficient(&A5_gridfunc);
    auto A8_coeff = mfem::GridFunctionCoefficient(&A8_gridfunc);
    auto A10_coeff = mfem::GridFunctionCoefficient(&A10_gridfunc);
    auto A11_coeff = mfem::GridFunctionCoefficient(&A11_gridfunc);
    auto A13_coeff = mfem::GridFunctionCoefficient(&A13_gridfunc);
    auto A14_coeff = mfem::GridFunctionCoefficient(&A14_gridfunc);
    auto A15_coeff = mfem::GridFunctionCoefficient(&A15_gridfunc);

    MicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProperties(lambda_coeff, mu_coeff, b1_coeff, b2_coeff, b3_coeff,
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
    mfem::Array<int> uDirichletBCDOFs, phiDirichletBCDOFs;
    mfem::Array<int> LeftEdgeDirichletBCDOFs, RightEdgeDirichletBCDOFs;
    mfem::Array<int> LeftEdge({0, 0, 0, 1}), RightEdge({0, 1, 0, 0});

    if (BoundaryConditionType == 0)
    {  
        // Get all essential dofs
        u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
        uDirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
        uDirichletBCDOFs.Sort();
        
        // Assemble the right hand side top block
        f.Update(&u_space, b.GetBlock(0), 0);
        auto xForceComponent = mfem::Vector({0., uBoundaryCondition, 0., 0.});
        auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
        BoundaryForce.Set(0, new mfem::PWConstCoefficient(xForceComponent));
        BoundaryForce.Set(1, new mfem::ConstantCoefficient(0.));
        f.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
        f.Assemble();
        f.SyncAliasMemory(b);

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

    if (ResultDirectory == "../results/Timing/")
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
    else if (ResultDirectory == "../results/SizeEffects/")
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
