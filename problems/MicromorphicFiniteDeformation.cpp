#include "mfem.hpp"
#include "micromorphic.hpp"
#include <string>
#include <fstream>

int main(int argc, char** argv)
{
    auto lambda = mfem::ConstantCoefficient(400.);
    auto mu = mfem::ConstantCoefficient(200.);
    auto eta = mfem::ConstantCoefficient(400.);
    auto nu = mfem::ConstantCoefficient(100.);
    auto kappa = mfem::ConstantCoefficient(200.);
    auto tau = mfem::ConstantCoefficient(50.);
    auto sigma = mfem::ConstantCoefficient(25.);
    auto tau1 = mfem::ConstantCoefficient(0.);
    auto tau2 = mfem::ConstantCoefficient(0.);
    auto tau3 = mfem::ConstantCoefficient(0.);
    auto tau4 = mfem::ConstantCoefficient(0.);
    auto tau5 = mfem::ConstantCoefficient(0.);
    auto tau6 = mfem::ConstantCoefficient(0.);
    auto tau7 = mfem::ConstantCoefficient(5.);
    auto tau8 = mfem::ConstantCoefficient(0.);
    auto tau9 = mfem::ConstantCoefficient(0.);
    auto tau10 = mfem::ConstantCoefficient(0.);
    auto tau11 = mfem::ConstantCoefficient(0.);

    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string mesh_file = "../meshes/UnitSquare_2.msh"; // Smallest mesh with 16 elements        
    mfem::Mesh mesh = mfem::Mesh(mesh_file.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<mfem::FiniteElementSpace*> fespaces(2);
    fespaces[0] = &u_space;
    fespaces[1] = &phi_space;

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    ess_bdr_u = 0;
    ess_bdr_u[1] = 1;
    ess_bdr_u[3] = 1;

    mfem::Array<int> ess_bdr_phi(mesh.bdr_attributes.Max());
    ess_bdr_phi = 0;
    ess_bdr_phi[1] = 1;
    ess_bdr_phi[3] = 1;

    mfem::Array<int> u_bc_dofs, phi_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);
    phi_space.GetEssentialTrueDofs(ess_bdr_phi, phi_bc_dofs);

    // Apply boundary condition values
    mfem::Array<int> LeftEdge({0, 0, 0, 1}), RightEdge({0, 1, 0, 0}), BothEdges({0, 1, 0, 1});
    mfem::Array<int> aux_dofs;
    
    u_space.GetEssentialTrueDofs(RightEdge, aux_dofs, 0);
    for (int i=0; i<aux_dofs.Size(); i++) {x.GetBlock(0)[aux_dofs[i]] = 0.1;}

    phi_space.GetEssentialTrueDofs(BothEdges, aux_dofs, 0);
    for (int i=0; i<aux_dofs.Size(); i++) {x.GetBlock(1)[aux_dofs[i]] = 0.1;}
    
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
    GSC.AddBoundaryConditionVDofs(u_bc_dofs, 0);
    GSC.AddBoundaryConditionVDofs(phi_bc_dofs, 1);
    GSC.CondenseGlobalLinearSystem();

    auto UMF = mfem::UMFPackSolver(GSC.GetStiffnessMatrix(), true);
    UMF.Mult(GSC.GetRightHandSideVector(), GSC.GetSolutionVector());
    GSC.RecoverGlobalSolution();

    mfem::Array<mfem::Array<int>*> ess_bdr(2);
    ess_bdr[0] = &ess_bdr_u;
    ess_bdr[1] = &ess_bdr_phi;

    mfem::Array<mfem::Vector*> rhs(2);
    rhs = nullptr;

    auto B = mfem::BlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBC(ess_bdr, rhs);

    auto GMRES_solver = mfem::GMRESSolver();
    GMRES_solver.iterative_mode = false;
    GMRES_solver.SetKDim(100);
    GMRES_solver.SetRelTol(1e-10);
    GMRES_solver.SetAbsTol(1e-12);
    GMRES_solver.SetMaxIter(20000);
    GMRES_solver.SetPrintLevel(0);

    auto newton_solver = mfem::NewtonSolver();
    newton_solver.iterative_mode = true;
    newton_solver.SetOperator(B);
    newton_solver.SetSolver(GMRES_solver);
    newton_solver.SetRelTol(1e-6);
    newton_solver.SetAbsTol(1e-8);
    newton_solver.SetMaxIter(100);
    newton_solver.SetPrintLevel(1);

    mfem::Vector zero;
    zero = 0.;
    newton_solver.Mult(zero, x);
    MFEM_VERIFY(newton_solver.GetConverged(), "Newton Solver did not converge.");

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    std::string filename = "../results/FiniteDeformation/micromorphic_result.vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    file.close();
    
    return 0;
}
