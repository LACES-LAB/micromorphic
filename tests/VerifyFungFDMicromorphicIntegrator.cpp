#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestMaterialProperties.hpp"
#include <random>
#include <cmath>

TEST_CASE("Fung 2-D Gradient Matrix Finite-Difference Verification")
{
    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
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

    double delta = 0.1; // Square is stretched by delta in all directions
    auto nodes = u_space.GetFE(0)->GetNodes(); // Mesh is comprised of single square
    int num_nodes = nodes.Size();
    for (int i=0; i<num_nodes; i++)
    {
        mfem::IntegrationPoint ip = nodes.IntPoint(i);
        x.GetBlock(0)[i] = ip.x*delta;
        x.GetBlock(0)[i+num_nodes] = ip.y*delta;
    }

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

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FungFDMicromorphicIntegrator(MicroMat));
    B.Mult(x, y1); // y1 is the residual for the solution vector

    // Approximate gradient using finite differences
    auto fd_grad = mfem::DenseMatrix(block_offsets[2], block_offsets[2]);
    double diff = 1e-8; 

    for (int j=0; j<block_offsets[2]; j++)
    {
        x[j] += diff;
        B.Mult(x, y2);
        x[j] -= diff;

        for (int i=0; i<block_offsets[2]; i++)
        {
            fd_grad(i,j) = (y2[i] - y1[i])/diff;
        }
    }

    mfem::Operator& grad = B.GetGradient(x); // Gradient from analytical method
    mfem::SparseMatrix& sparse_grad = dynamic_cast<mfem::SparseMatrix&>(grad);
    mfem::DenseMatrix dense_grad;
    sparse_grad.ToDenseMatrix(dense_grad);

    double error, max_error = 0.;
    int I, J;
    for (int i=0; i<fd_grad.Height(); i++)
    {
        for (int j=0; j<fd_grad.Width(); j++)
        {
            error = std::abs(dense_grad(i,j) - fd_grad(i,j));
            if (error > max_error) 
            {   
                max_error = error;
                I = i;
                J = j;
            }
        }
    }

    REQUIRE_THAT((max_error/std::abs(fd_grad(I,J))), Catch::Matchers::WithinAbs(0., 1e-6));
}

TEST_CASE("Fung 3-D Gradient Matrix Finite-Difference Verification")
{
    FungMicromorphicMaterial MicroMat;
    MicroMat.Set3DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f, A7f, A8f, A9f, A10f, A11f, 
                            A12f, A13f, A14f, A15f, A16f, A17f, A18f, A19f, A20f, A21f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/SingleUnitHex.msh";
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

    double delta = 0.1; // Cube is stretched by delta in all directions
    auto nodes = u_space.GetFE(0)->GetNodes(); // Mesh is comprised of single cube
    int num_nodes = nodes.Size();
    for (int i=0; i<num_nodes; i++)
    {
        mfem::IntegrationPoint ip = nodes.IntPoint(i);
        x.GetBlock(0)[i] = ip.x*delta;
        x.GetBlock(0)[i+num_nodes] = ip.y*delta;
        x.GetBlock(0)[i+2*num_nodes] = ip.z*delta;
    }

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

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FungFDMicromorphicIntegrator(MicroMat));
    B.Mult(x, y1); // y1 is the residual for the solution vector

    // Approximate gradient using finite differences
    auto fd_grad = mfem::DenseMatrix(block_offsets[2], block_offsets[2]);
    double diff = 1e-8; 

    for (int j=0; j<block_offsets[2]; j++)
    {
        x[j] += diff;
        B.Mult(x, y2);
        x[j] -= diff;

        for (int i=0; i<block_offsets[2]; i++)
        {
            fd_grad(i,j) = (y2[i] - y1[i])/diff;
        }
    }

    mfem::Operator& grad = B.GetGradient(x); // Gradient from analytical method
    mfem::SparseMatrix& sparse_grad = dynamic_cast<mfem::SparseMatrix&>(grad);
    mfem::DenseMatrix dense_grad;
    sparse_grad.ToDenseMatrix(dense_grad);

    double error, max_error = 0.;
    int I, J;
    for (int i=0; i<fd_grad.Height(); i++)
    {
        for (int j=0; j<fd_grad.Width(); j++)
        {
            error = std::abs(dense_grad(i,j) - fd_grad(i,j));
            if (error > max_error) 
            {   
                max_error = error;
                I = i;
                J = j;
            }
        }
    }
    
    REQUIRE_THAT((max_error/std::abs(fd_grad(I,J))), Catch::Matchers::WithinAbs(0., 1e-6));
}
