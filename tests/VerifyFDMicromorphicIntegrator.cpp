#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestMaterialProperties.hpp"
#include <random>
#include <cmath>

TEST_CASE("Eringen's Finite Deformation Isotropic Micromorphic Elasticity 2-D Quadrilateral Nonlinear Solve")
{
    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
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

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    mfem::BlockVector mms_residual(block_offsets);
    mms_residual = 0.;
    mms_residual.SyncToBlocks();
    mms_residual.SyncFromBlocks();
    ComputeExactFiniteDeformationBLMResidual(fespaces, MicroMat, mms_residual.GetBlock(0));
    ComputeExactFiniteDeformationBAMResidual(fespaces, MicroMat, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2025);
    std::uniform_real_distribution<> dist(-0.08, 0.08); // Random solution 8% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*(1.+dist(gen));}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*(1.+dist(gen));}

    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    ess_bdr_u = 1;

    mfem::Array<int> ess_bdr_phi(mesh.bdr_attributes.Max());
    ess_bdr_phi = 1;

    mfem::Array<int> u_bc_dofs, phi_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);
    phi_space.GetEssentialTrueDofs(ess_bdr_phi, phi_bc_dofs);

    mfem::Array<mfem::Array<int>*> ess_bdr(2);
    ess_bdr[0] = &ess_bdr_u;
    ess_bdr[1] = &ess_bdr_phi;

    // Overwrite boundary dofs with the exact solution
    PopulateBoundaryVals(u_exact, u_bc_dofs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = BlockMatrixNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBC(ess_bdr, rhs);

    auto ins = IncrementalNewtonSolver();
    ins.SetOperator(B);
    ins.SetRelTol(1e-12);
    ins.SetAbsTol(1e-10);
    ins.SetMaxIter(30);
    ins.SetPrintLevel(1);
    ins.SetScalingFactor(1.);
    ins.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-7));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-7));
}

TEST_CASE("Eringen's Finite Deformation Isotropic Micromorphic Elasticity 2-D Triangle Nonlinear Solve")
{
    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/TriangleUnitSquare.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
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

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    mfem::BlockVector mms_residual(block_offsets);
    mms_residual = 0.;
    mms_residual.SyncToBlocks();
    mms_residual.SyncFromBlocks();
    ComputeExactFiniteDeformationBLMResidual(fespaces, MicroMat, mms_residual.GetBlock(0));
    ComputeExactFiniteDeformationBAMResidual(fespaces, MicroMat, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2024);
    std::uniform_real_distribution<> dist(-0.08, 0.08); // Random solution 8% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*(1.+dist(gen));}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*(1.+dist(gen));}

    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    ess_bdr_u = 1;

    mfem::Array<int> ess_bdr_phi(mesh.bdr_attributes.Max());
    ess_bdr_phi = 1;

    mfem::Array<int> u_bc_dofs, phi_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);
    phi_space.GetEssentialTrueDofs(ess_bdr_phi, phi_bc_dofs);

    mfem::Array<mfem::Array<int>*> ess_bdr(2);
    ess_bdr[0] = &ess_bdr_u;
    ess_bdr[1] = &ess_bdr_phi;

    // Overwrite boundary dofs with the exact solution
    PopulateBoundaryVals(u_exact, u_bc_dofs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = BlockMatrixNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBC(ess_bdr, rhs);

    auto ins = IncrementalNewtonSolver();
    ins.SetOperator(B);
    ins.SetRelTol(1e-12);
    ins.SetAbsTol(1e-10);
    ins.SetMaxIter(30);
    ins.SetPrintLevel(1);
    ins.SetScalingFactor(1.);
    ins.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-7));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-7));
}

TEST_CASE("Gradient Matrix Finite-Difference Verification")
{
    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare.msh";      
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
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

    auto y1 = mfem::BlockVector(block_offsets);
    y1 = 0.;
    y1.SyncToBlocks();
    y1.SyncFromBlocks();

    auto y2 = mfem::BlockVector(block_offsets);
    y2 = 0.;
    y2.SyncToBlocks();
    y2.SyncFromBlocks();

    auto B = BlockMatrixNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.Mult(x, y1); // y1 is the residual for the solution vector

    mfem::Operator& grad = B.GetGradient(x); // Gradient from analytical method

    // Approximate gradient using finite differences
    auto fd_grad = mfem::DenseMatrix(block_offsets[2], block_offsets[2]);
    double diff = 1e-8; 

    for (int j=0; j<block_offsets[2]; j++)
    {
        x[j] += diff;
        B.Mult(x,y2);
        x[j] -= diff;

        for (int i=0; i<block_offsets[2]; i++)
        {
            fd_grad(i,j) = (y2[i] - y1[i])/diff;
        }
    }

    mfem::SparseMatrix& sparse_grad = dynamic_cast<mfem::SparseMatrix&>(grad);
    mfem::DenseMatrix dense_grad;
    sparse_grad.ToDenseMatrix(dense_grad);

    double error, max_error = 0.;
    mfem::Array<int> idxs(2);

    for (int i=0; i<fd_grad.Height(); i++)
    {
        for (int j=0; j<fd_grad.Width(); j++)
        {
            error = std::abs(dense_grad(i,j) - fd_grad(i,j));
            if (error > max_error) {max_error = error;}
        }
    }

    std::cout << max_error << "\n";

    // 1e-3 tolerance corresponds to less than 1e-11 change in residual
    REQUIRE_THAT(max_error, Catch::Matchers::WithinAbs(0., 1e-3));
}
