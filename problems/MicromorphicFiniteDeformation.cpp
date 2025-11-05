#include "mfem.hpp"
#include "micromorphic.hpp"
#include <string>
#include <fstream>

int main(int argc, char** argv)
{
    auto lambda = mfem::ConstantCoefficient(100.);
    auto mu = mfem::ConstantCoefficient(200.);
    auto eta = mfem::ConstantCoefficient(100.);
    auto nu = mfem::ConstantCoefficient(0.);
    auto kappa = mfem::ConstantCoefficient(200.);
    auto tau = mfem::ConstantCoefficient(0.);
    auto sigma = mfem::ConstantCoefficient(0.);
    auto tau1 = mfem::ConstantCoefficient(0.);
    auto tau2 = mfem::ConstantCoefficient(0.);
    auto tau3 = mfem::ConstantCoefficient(0.);
    auto tau4 = mfem::ConstantCoefficient(0.);
    auto tau5 = mfem::ConstantCoefficient(0.);
    auto tau6 = mfem::ConstantCoefficient(0.);
    auto tau7 = mfem::ConstantCoefficient(20.);
    auto tau8 = mfem::ConstantCoefficient(0.);
    auto tau9 = mfem::ConstantCoefficient(0.);
    auto tau10 = mfem::ConstantCoefficient(0.);
    auto tau11 = mfem::ConstantCoefficient(0.);

    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string mesh_file = "../meshes/UnitSquare_0.msh"; // Smallest mesh with 16 elements        
    mfem::Mesh mesh = mfem::Mesh(mesh_file.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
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

    mfem::Array<mfem::Array<int>*> ess_bdr(2);
    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    mfem::Array<int> ess_bdr_phi(mesh.bdr_attributes.Max());
    ess_bdr_u = 0;
    ess_bdr_phi = 0;

    ess_bdr_u[1] = 1;
    ess_bdr_phi[1] = 1;
    ess_bdr_u[3] = 1;
    ess_bdr_phi[3] = 1;

    ess_bdr[0] = &ess_bdr_u;
    ess_bdr[1] = &ess_bdr_phi;

    mfem::Array<mfem::Vector*> rhs(2);
    rhs = nullptr;

    // Apply boundary condition values
    mfem::Array<int> u_bc_dofs, phi_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);
    phi_space.GetEssentialTrueDofs(ess_bdr_phi, phi_bc_dofs);
    for (int ii=0; ii<u_bc_dofs.Size(); ii++) {x.GetBlock(0)[u_bc_dofs[ii]] = 0.;}
    for (int jj=0; jj<phi_bc_dofs.Size(); jj++) {x.GetBlock(1)[phi_bc_dofs[jj]] = 0.;}

    auto A = mfem::BlockNonlinearForm(fespaces);
    A.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    A.SetEssentialBC(ess_bdr, rhs);

    auto GMRES_solver = mfem::GMRESSolver();
    GMRES_solver.iterative_mode = true;
    GMRES_solver.SetKDim(100);
    GMRES_solver.SetRelTol(1e-6);
    GMRES_solver.SetAbsTol(1e-8);
    GMRES_solver.SetMaxIter(1000);
    GMRES_solver.SetPrintLevel(1);

    auto newton_solver = mfem::NewtonSolver();
    newton_solver.iterative_mode = true;
    newton_solver.SetOperator(A);
    newton_solver.SetSolver(GMRES_solver);
    newton_solver.SetRelTol(1e-6);
    newton_solver.SetAbsTol(1e-8);
    newton_solver.SetMaxIter(10);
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
