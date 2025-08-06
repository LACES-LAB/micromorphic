#include <fstream>
#include <string>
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
    double InclusionRadius = 0.001;
    double RadialDisplacement = 0.;
    double tol = 1e-12;

    // Parse command line inputs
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
    args.AddOption(&InclusionRadius, "-ir", "--InclusionRadius", "Inclusion Radius");
    args.AddOption(&RadialDisplacement, "-d", "--RadialDisplacement", "Radial Inclusion Displacement");
    args.Parse();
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

    MicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProperties(lambda_coeff, mu_coeff, b1_coeff, b2_coeff, b3_coeff,
                                    g1_coeff, g2_coeff, A1_coeff, A2_coeff, A3_coeff,
                                    A4_coeff, A5_coeff, A8_coeff, A10_coeff, A11_coeff,
                                    A13_coeff, A14_coeff, A15_coeff);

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
    x.GetBlock(0) = 0.;
    x.GetBlock(1) = 0.;
    x.SyncFromBlocks();
    x.SyncToBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b.GetBlock(0) = 0.;
    b.GetBlock(1) = 0.;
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
        NodeCoords = 0.;
        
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
                x.GetBlock(0)[vdofs[ii]] = RadialDisplacement * NodeCoords(0, ii) / r;
                x.GetBlock(0)[vdofs[ii+dof]] = RadialDisplacement * NodeCoords(1,ii) / r;
                uDirichletBCDOFs.Append(vdofs[ii]);
                uDirichletBCDOFs.Append(vdofs[ii+dof]);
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
            NodeCoords = 0.;
            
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

    auto GSC = GlobalStaticCondensation();
    GSC.AddGlobalLinearSystem(A.CreateMonolithic(), &x, &b, true);
    GSC.AddBlockOffsets(block_offsets);
    GSC.AddBoundaryConditionVDofs(uDirichletBCDOFs, 0);
    GSC.AddBoundaryConditionVDofs(phiDirichletBCDOFs, 1);
    GSC.CondenseGlobalLinearSystem();

    auto UMF = mfem::UMFPackSolver(GSC.GetStiffnessMatrix(), true);
    UMF.Mult(GSC.GetRightHandSideVector(), GSC.GetSolutionVector());
    GSC.RecoverGlobalSolution();

    mfem::GridFunction u; //, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    //phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    std::string filename = ResultDirectory + "micromorphic_result_" + std::to_string(II) + ".vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    //phi.SaveVTK(file, "phi", 0);
    file.close();
    
    return 0;
}
