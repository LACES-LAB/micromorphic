#include <fstream>
#include <string>
#include "mfem.hpp"
#include "micromorphic.hpp"

int main(int argc, char** argv)
{
    // Boundary condition values
    double u_bc = 0.6;
    double phi_bc = u_bc;

    // Material property values
    double ls = 0.001;
    auto lambda = mfem::ConstantCoefficient(4e6);
    auto mu = mfem::ConstantCoefficient(2e6);
    auto eta = mfem::ConstantCoefficient(0.);
    auto nu = mfem::ConstantCoefficient(0.);
    auto kappa = mfem::ConstantCoefficient(1e6);
    auto tau = mfem::ConstantCoefficient(0.);
    auto sigma = mfem::ConstantCoefficient(0.);
    auto tau1 = mfem::ConstantCoefficient(0.);
    auto tau2 = mfem::ConstantCoefficient(0.);
    auto tau3 = mfem::ConstantCoefficient(0.);
    auto tau4 = mfem::ConstantCoefficient(0.);
    auto tau5 = mfem::ConstantCoefficient(0.);
    auto tau6 = mfem::ConstantCoefficient(0.);
    auto tau7 = mfem::ConstantCoefficient(2e6*std::pow(ls,2));
    auto tau8 = mfem::ConstantCoefficient(0.);
    auto tau9 = mfem::ConstantCoefficient(0.);
    auto tau10 = mfem::ConstantCoefficient(0.);
    auto tau11 = mfem::ConstantCoefficient(0.);

    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string mesh_file = "../meshes/UnitSquare_8.msh";       
    mfem::Mesh mesh = mfem::Mesh(mesh_file.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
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

    // Set the non-zero displacement values in the solution vector
    u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
    for(unsigned int ii=0; ii<RightEdgeDirichletBCDOFs.Size(); ii++)
    {
        x.GetBlock(0)[RightEdgeDirichletBCDOFs[ii]] = u_bc;
    }  

    // Get all essential dofs for left and right edges in u space
    u_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
    u_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs);
    uDirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
    uDirichletBCDOFs.Append(RightEdgeDirichletBCDOFs);
    uDirichletBCDOFs.Sort();

    // Set micro displacement gradient values in the solution vector
    phi_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs, 0);
    for (unsigned int j=0; j<LeftEdgeDirichletBCDOFs.Size(); j++)
    {
        x.GetBlock(1)[LeftEdgeDirichletBCDOFs[j]] = phi_bc;
    }
    phi_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs, 0);
    for (unsigned int k=0; k<RightEdgeDirichletBCDOFs.Size(); k++)
    {
        x.GetBlock(1)[RightEdgeDirichletBCDOFs[k]] = phi_bc;
    }

    // Get all essential dofs for left and right phi space
    phi_space.GetEssentialTrueDofs(LeftEdge, LeftEdgeDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(RightEdge, RightEdgeDirichletBCDOFs);
    phiDirichletBCDOFs.Append(LeftEdgeDirichletBCDOFs);
    phiDirichletBCDOFs.Append(RightEdgeDirichletBCDOFs);
    phiDirichletBCDOFs.Sort();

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

    std::string filename = "../results/FiniteDeformation/linear_uniaxial_micromorphic_result.vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    file.close();

    return 0;
}
