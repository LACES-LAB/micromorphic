#include <fstream>
#include <string>
#include "mfem.hpp"
#include "MicromorphicIntegrator.hpp"
#include "MicromorphicStressStrain.hpp"
#include "GlobalStaticCondensation.hpp"

int main(int argc, char *argv[])
{   
    // Material parameters
    double Lambda, Mu, b_1, b_2, b_3, g_1, g_2;
    double A_1, A_2, A_3, A_4, A_5, A_8, A_10, A_11, A_13, A_14, A_15;

    // Simulation parameters
    std::string MeshFile, ResultDirectory;
    int II = 0;   
    double InclusionRadius = 0.001;
    double RadialDisplacement = 0.;
    double RadialForce = 0.;
    double tol = 1e-12;

    // Parse options from command line input
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-M", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-R", "--ResultDirectory", "Result Directory");
    args.AddOption(&II, "-II", "--II", "Utility Index");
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
    args.AddOption(&InclusionRadius, "-ri", "--InclusionRadius", "Inclusion Radius");
    args.AddOption(&RadialDisplacement, "-d", "--RadialDisplacement", "Radial Inclusion Displacement");
    args.AddOption(&RadialForce, "-f", "--RadialForce", "Radial Inclusion Force");
    args.Parse();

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

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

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
    x.GetBlock(0) = 0.0;
    x.GetBlock(1) = 0.0;
    x.SyncFromBlocks();
    x.SyncToBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b.GetBlock(0) = 0.0;
    b.GetBlock(1) = 0.0;
    b.SyncFromBlocks();
    b.SyncToBlocks();
 
    mfem::Array<int> FarField({0,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(FarField, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(FarField, phiDirichletBCDOFs);

    mfem::Array<int> vdofs;
    mfem::DenseMatrix NodeCoords;

    // Radial contraction boundary condition for u
    for(int bdr_el=0; bdr_el<u_space.GetNBE(); bdr_el++)
    {
        const mfem::FiniteElement *BE = u_space.GetBE(bdr_el);
        int dof = BE->GetDof();
        
        NodeCoords.SetSize(dim, dof);
        NodeCoords = 0.0;
        
        mfem::ElementTransformation *Tr = u_space.GetBdrElementTransformation(bdr_el);
        const mfem::IntegrationRule nodes = BE->GetNodes(); 
        Tr->Transform(nodes, NodeCoords);

        vdofs.SetSize(dim*dof);
        u_space.GetBdrElementVDofs(bdr_el, vdofs);

        for(int ii=0; ii<dof; ii++)
        { 
            double r = std::sqrt(std::pow(NodeCoords(0, ii), 2) + std::pow(NodeCoords(1, ii), 2));
            if (std::abs(r - InclusionRadius) < tol)
            {
                if (std::abs(RadialDisplacement) > tol)
                {
                    x.GetBlock(0)[vdofs[ii]] = RadialDisplacement * NodeCoords(0, ii) / r;
                    x.GetBlock(0)[vdofs[ii+dof]] = RadialDisplacement * NodeCoords(1,ii) / r;

                    uDirichletBCDOFs.Append(vdofs[ii]);
                    uDirichletBCDOFs.Append(vdofs[ii+dof]);
                }
                else if (std::abs(RadialForce) > tol)
                {
                    b.GetBlock(0)[vdofs[ii]] = RadialForce * NodeCoords(0, ii) / r;
                    b.GetBlock(0)[vdofs[ii+dof]] = RadialForce * NodeCoords(1, ii) / r;
                }
            }
        }
    }
    uDirichletBCDOFs.Sort();

    // Radial contraction boundary condition for phi
    if (std::abs(RadialDisplacement) > tol)
    {
        for(int bdr_el=0; bdr_el<phi_space.GetNBE(); bdr_el++)
        {
            const mfem::FiniteElement *BE = phi_space.GetBE(bdr_el);
            int dof = BE->GetDof();
            
            NodeCoords.SetSize(dim, dof);
            NodeCoords = 0.0;
            
            mfem::ElementTransformation *Tr = phi_space.GetBdrElementTransformation(bdr_el);
            const mfem::IntegrationRule nodes = BE->GetNodes(); 
            Tr->Transform(nodes, NodeCoords);

            vdofs.SetSize(dim*dof);
            phi_space.GetBdrElementVDofs(bdr_el, vdofs);

            for(int ii=0; ii<dof; ii++)
            { 
                double r = std::sqrt(std::pow(NodeCoords(0,ii), 2) + std::pow(NodeCoords(1,ii), 2));
                if (std::abs(r - InclusionRadius) < tol)
                {
                    x.GetBlock(1)[vdofs[ii]] = RadialDisplacement * (1./r - std::pow(NodeCoords(0, ii), 2) / std::pow(r, 3));
                    x.GetBlock(1)[vdofs[ii+dof]] = RadialDisplacement * -(NodeCoords(0, ii) * NodeCoords(1, ii) / std::pow(r, 3));
                    x.GetBlock(1)[vdofs[ii+2*dof]] = RadialDisplacement * -(NodeCoords(0, ii) * NodeCoords(1, ii) / std::pow(r, 3));
                    x.GetBlock(1)[vdofs[ii+3*dof]] = RadialDisplacement * (1./r - std::pow(NodeCoords(1, ii), 2) / std::pow(r, 3));

                    phiDirichletBCDOFs.Append(vdofs[ii]);
                    phiDirichletBCDOFs.Append(vdofs[ii+dof]);
                    phiDirichletBCDOFs.Append(vdofs[ii+2*dof]);
                    phiDirichletBCDOFs.Append(vdofs[ii+3*dof]);
                }
            }
        }
    }
    phiDirichletBCDOFs.Sort();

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

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto eps = mfem::GridFunction(&dg_tensor_space);
    CalcStrain(u, eps);

    auto e = mfem::GridFunction(&dg_tensor_space);
    CalcCoupleStrain(u, phi, e);

    std::string filename = ResultDirectory + "micromorphic_result_" + std::to_string(II) + ".vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    eps.SaveVTK(file, "eps", 0);
    e.SaveVTK(file, "e", 0);
    file.close();
    
    return 0;
}
