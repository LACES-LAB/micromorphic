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
    double TopForce = 0., BottomPhi = 0.;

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
    args.AddOption(&TopForce, "-tf", "--TopForce", "Top edge force");
    args.AddOption(&BottomPhi, "-bp", "--BottomPhi", "Bottom edge phi yy");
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
    x.GetBlock(0) = 0.0;
    x.GetBlock(1) = 0.0;
    x.SyncFromBlocks();
    x.SyncToBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b.GetBlock(0) = 0.0;
    b.GetBlock(1) = 0.0;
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
    mfem::Array<int> TopEdgeDirichletBCDOFs, BottomEdgeDirichletBCDOFs;
    mfem::Array<int> TopEdge({0, 0, 0, 0, 1, 0, 0}), BottomEdge({0, 0, 0, 0, 0, 0, 1});

    f.Update(&u_space, b.GetBlock(0), 0);
    auto yForceComponent = mfem::Vector({0., 0., 0., 0., TopForce, 0., 0.});
    auto BoundaryForce = mfem::VectorArrayCoefficient(dim);
    BoundaryForce.Set(0, new mfem::ConstantCoefficient(0.));
    BoundaryForce.Set(1, new mfem::PWConstCoefficient(yForceComponent));
    f.AddBoundaryIntegrator(new mfem::VectorBoundaryLFIntegrator(BoundaryForce));
    f.Assemble();
    f.SyncAliasMemory(b);
    
    u_space.GetEssentialTrueDofs(BottomEdge, BottomEdgeDirichletBCDOFs);
    uDirichletBCDOFs.Append(BottomEdgeDirichletBCDOFs);

    phi_space.GetEssentialTrueDofs(BottomEdge, BottomEdgeDirichletBCDOFs, 3);
    for (int ii=0; ii<BottomEdgeDirichletBCDOFs.Size(); ii++)
    {
        x.GetBlock(1)[BottomEdgeDirichletBCDOFs[ii]] = BottomPhi;
    }
    phi_space.GetEssentialTrueDofs(BottomEdge, BottomEdgeDirichletBCDOFs);
    phiDirichletBCDOFs.Append(BottomEdgeDirichletBCDOFs);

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

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto eps = mfem::GridFunction(&dg_tensor_space);
    auto e = mfem::GridFunction(&dg_tensor_space);
    auto sigma = mfem::GridFunction(&dg_tensor_space);

    CalcStrain(u, eps);
    CalcMindlinCoupleStrain(u, phi, e);
    CalcMindlinCauchyStress(eps, e, MicroMat, sigma);

    std::string filename = ResultDirectory + "micromorphic_result_" + std::to_string(II) + ".vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    sigma.SaveVTK(file, "sigma", 0);
    file.close();

    return 0;
}
