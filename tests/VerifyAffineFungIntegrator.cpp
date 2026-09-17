#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "affine.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestMaterialProperties.hpp"
#include <random>
#include <cmath>
#include <string>

TEST_CASE("Affine Fung 2-D Quadrilateral Nonlinear MoMS Solve")
{
    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto mms_residual = mfem::GridFunction(&u_space);
    ManufactureAffineBLMResidual<MaterialDescription::AffineFung>(u_space, material, mms_residual);

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2025);
    std::uniform_real_distribution<> dist(0.95, 1.05); // Random solution 5% off
    
    auto x = mfem::GridFunction(&u_space);
    for (int i=0; i<u_exact.Size(); i++) {x[i] = u_exact[i]*dist(gen);}

    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    ess_bdr_u = 1;

    mfem::Array<int> u_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);

    // Overwrite boundary dofs with the exact solution
    SetBoundaryConditionValues(u_exact, u_bc_dofs, x);

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.SetEssentialBC(ess_bdr_u, &mms_residual);

    auto umf = mfem::UMFPackSolver();
    auto ns = mfem::NewtonSolver();
    ns.SetOperator(B);
    ns.SetSolver(umf);
    ns.SetRelTol(1e-16);
    ns.SetAbsTol(1e-14);
    ns.SetMaxIter(30);
    ns.SetPrintLevel(1);
    ns.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x, u_exact), Catch::Matchers::WithinAbs(0., 1e-4));
}

TEST_CASE("Affine Fung 2-D Triangle Nonlinear MoMS Solve")
{
    std::string MeshFile = "../../tests/meshes/TriangleUnitSquare.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto mms_residual = mfem::GridFunction(&u_space);
    ManufactureAffineBLMResidual<MaterialDescription::AffineFung>(u_space, material, mms_residual);

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2025);
    std::uniform_real_distribution<> dist(0.95, 1.05); // Random solution 5% off
    
    auto x = mfem::GridFunction(&u_space);
    for (int i=0; i<u_exact.Size(); i++) {x[i] = u_exact[i]*dist(gen);}

    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    ess_bdr_u = 1;

    mfem::Array<int> u_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);

    // Overwrite boundary dofs with the exact solution
    SetBoundaryConditionValues(u_exact, u_bc_dofs, x);

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.SetEssentialBC(ess_bdr_u, &mms_residual);

    auto umf = mfem::UMFPackSolver();
    auto ns = mfem::NewtonSolver();
    ns.SetOperator(B);
    ns.SetSolver(umf);
    ns.SetRelTol(1e-16);
    ns.SetAbsTol(1e-14);
    ns.SetMaxIter(30);
    ns.SetPrintLevel(1);
    ns.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x, u_exact), Catch::Matchers::WithinAbs(0., 1e-4));
}

TEST_CASE("Affine Fung 2-D Gradient Matrix Finite-Difference Verification")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto x = mfem::GridFunction(&u_space);
    x = 0.;

    double delta = 0.1; // Square is stretched by delta in all directions
    auto nodes = u_space.GetFE(0)->GetNodes(); // Mesh is comprised of single square
    int num_nodes = nodes.Size();
    for (int i=0; i<num_nodes; i++)
    {
        mfem::IntegrationPoint ip = nodes.IntPoint(i);
        x[i] = ip.x*delta;
        x[i+num_nodes] = ip.y*delta;
    }

    auto y1 = mfem::GridFunction(&u_space);
    y1 = 0.;

    auto y2 = mfem::GridFunction(&u_space);
    y2 = 0.;

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.Mult(x, y1); // y1 is the residual for the solution vector

    // Approximate gradient using finite differences
    auto fd_grad = mfem::DenseMatrix(u_space.GetVSize(), u_space.GetVSize());
    double diff = 1e-8; 

    for (int j=0; j<u_space.GetVSize(); j++)
    {
        x[j] += diff;
        B.Mult(x, y2);
        x[j] -= diff;

        for (int i=0; i<u_space.GetVSize(); i++)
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

TEST_CASE("Affine Fung 3-D Gradient Matrix Finite-Difference Verification")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitHex.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto x = mfem::GridFunction(&u_space);
    x = 0.;

    double delta = 0.1; // Square is stretched by delta in all directions
    auto nodes = u_space.GetFE(0)->GetNodes(); // Mesh is comprised of single square
    int num_nodes = nodes.Size();
    for (int i=0; i<num_nodes; i++)
    {
        mfem::IntegrationPoint ip = nodes.IntPoint(i);
        x[i] = ip.x*delta;
        x[i+num_nodes] = ip.y*delta;
        x[i+2*num_nodes] = ip.z*delta;
    }

    auto y1 = mfem::GridFunction(&u_space);
    y1 = 0.;

    auto y2 = mfem::GridFunction(&u_space);
    y2 = 0.;

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f, A7f, A8f, 
                                        A9f, A10f, A11f, A12f, A13f, A14f, A15f, 
                                        A16f, A17f, A18f, A19f, A20f, A21f);

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.Mult(x, y1); // y1 is the residual for the solution vector

    // Approximate gradient using finite differences
    auto fd_grad = mfem::DenseMatrix(u_space.GetVSize(), u_space.GetVSize());
    double diff = 1e-8; 

    for (int j=0; j<u_space.GetVSize(); j++)
    {
        x[j] += diff;
        B.Mult(x, y2);
        x[j] -= diff;

        for (int i=0; i<u_space.GetVSize(); i++)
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

TEST_CASE("Affine Fung MoMS Convergence")
{
    int num_meshes = 6;
    mfem::Array<double> errors(num_meshes);
    mfem::Array<int> num_elements(num_meshes);

    for (int i=0; i<num_meshes; i++)
    {
        std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare" 
                                + std::to_string(i) + ".msh";
        mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
        int dim = mesh.Dimension();

        // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
        auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
        auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

        auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);

        auto u_exact = mfem::GridFunction(&u_space);
        ComputeExactDisplacements(u_exact);

        auto mms_residual = mfem::GridFunction(&u_space);
        ManufactureAffineBLMResidual<MaterialDescription::AffineFung>(u_space, material, mms_residual);

        // Create the initial guess based on the perturbed exact solution
        std::mt19937 gen(2025);
        std::uniform_real_distribution<> dist(0.98, 1.02); // Random solution 2% off
        
        auto x = mfem::GridFunction(&u_space);
        for (int i=0; i<u_exact.Size(); i++) {x[i] = u_exact[i]*dist(gen);}

        mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
        ess_bdr_u = 1;

        mfem::Array<int> u_bc_dofs;
        u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);

        // Overwrite boundary dofs with the exact solution
        SetBoundaryConditionValues(u_exact, u_bc_dofs, x);

        auto B = CustomNonlinearForm(u_space);
        B.AddDomainIntegrator(new AffineFungIntegrator(material));
        B.SetEssentialBC(ess_bdr_u, &mms_residual);

        auto umf = mfem::UMFPackSolver();
        auto ns = mfem::NewtonSolver();
        ns.SetOperator(B);
        ns.SetSolver(umf);
        ns.SetRelTol(1e-16);
        ns.SetAbsTol(1e-12);
        ns.SetMaxIter(30);
        ns.SetPrintLevel(0);
        ns.Mult(mms_residual, x);

        num_elements[i] = u_space.GetNE();
        errors[i] = ComputeTotalError(x, u_exact);
    }

    for (int i=0; i<num_meshes-1; i++)
    {
        REQUIRE(((errors[i+1] < errors[i]) && (errors[i] < 1e-4)));

    }
}
