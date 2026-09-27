#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestParameters.hpp"
#include <random>
#include <cmath>
#include <string>
#include <filesystem>

TEST_CASE("Micromorphic Eringen Fung 2-D Quadrilateral Nonlinear MoMS Solve")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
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
    ManufactureMicromorphicBLMResidual<NonlinearFormulation::Eringen, MaterialDescription::MicromorphicFung>
                                        (fespaces, material, mms_residual.GetBlock(0));
    ManufactureMicromorphicBAMResidual<NonlinearFormulation::Eringen>(fespaces, material, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2025);
    std::uniform_real_distribution<> dist(0.9, 1.1); // Random solution 10% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*dist(gen);}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*dist(gen);}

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
    SetBoundaryConditionValues(u_exact, u_bc_dofs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Eringen));
    B.SetEssentialBC(ess_bdr, rhs);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-16); // Due to huge starting residual
    cns.SetAbsTol(1e-11);
    cns.SetMaxIter(30);
    cns.SetPrintLevel(1);
    cns.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-7));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-6));
    
    #ifdef OUTPUT_MICROMORPHIC_MOMS_ERROR

        mfem::GridFunction u, phi;
        u.MakeRef(&u_space, x.GetBlock(0), 0);
        phi.MakeRef(&phi_space, x.GetBlock(1), 0);

        auto u_error = mfem::GridFunction(&u_space);
        for (int i=0; i<u.Size(); i++) {u_error[i] = std::abs(u_exact[i] - u[i]);}

        auto phi_error = mfem::GridFunction(&phi_space);
        for (int i=0; i<phi.Size(); i++) {phi_error[i] = std::abs(phi_exact[i] - phi[i]);}
        
        auto Forbenius_phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, 1);
        auto Forbenius_phi_error = mfem::GridFunction(&Forbenius_phi_space);
        CalcForbeniusNorm(phi_error, Forbenius_phi_error);

        std::ofstream file("../../results/MoMS/Eringen_Fung_field_error.vtk");
        file.precision(16);
        mesh.PrintVTK(file, 0);
        u_error.SaveVTK(file, "u_error", 0);
        phi_error.SaveVTK(file, "phi_error", 0);
        Forbenius_phi_error.SaveVTK(file, "Forbenius_phi_error", 0);
        file.close();

    #endif
}

TEST_CASE("Micromorphic Eringen Fung 2-D Triangle Nonlinear MoMS Solve")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    ManufactureMicromorphicBLMResidual<NonlinearFormulation::Eringen, MaterialDescription::MicromorphicFung>
                                        (fespaces, material, mms_residual.GetBlock(0));
    ManufactureMicromorphicBAMResidual<NonlinearFormulation::Eringen>(fespaces, material, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2025);
    std::uniform_real_distribution<> dist(0.9, 1.1); // Random solution 10% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*dist(gen);}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*dist(gen);}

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
    SetBoundaryConditionValues(u_exact, u_bc_dofs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Eringen));
    B.SetEssentialBC(ess_bdr, rhs);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-16); // Due to huge starting residual
    cns.SetAbsTol(1e-11);
    cns.SetMaxIter(30);
    cns.SetPrintLevel(1);
    cns.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-7));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-6));
}

TEST_CASE("Micromorphic Fung Eringen 2-D Gradient Matrix Finite-Difference Verification")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Eringen));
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

TEST_CASE("Micromorphic Fung Eringen 3-D Gradient Matrix Finite-Difference Verification")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f, A7f, A8f, A9f, A10f, A11f, 
                            A12f, A13f, A14f, A15f, A16f, A17f, A18f, A19f, A20f, A21f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Eringen));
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

TEST_CASE("Micromorphic Eringen Fung MoMS Convergence")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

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
        ManufactureMicromorphicBLMResidual<NonlinearFormulation::Eringen, MaterialDescription::MicromorphicFung>
                                            (fespaces, material, mms_residual.GetBlock(0));
        ManufactureMicromorphicBAMResidual<NonlinearFormulation::Eringen>(fespaces, material, mms_residual.GetBlock(1));

        auto x = mfem::BlockVector(block_offsets);
        x = 0.;
        x.SyncToBlocks();
        x.SyncFromBlocks();

        // Create the initial guess based on the perturbed exact solution
        std::mt19937 gen(2025);
        std::uniform_real_distribution<> dist(0.98, 1.02); // Random solution 2% off
        
        for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*dist(gen);}
        for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*dist(gen);}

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
        SetBoundaryConditionValues(u_exact, u_bc_dofs, x.GetBlock(0));
        SetBoundaryConditionValues(phi_exact, phi_bc_dofs, x.GetBlock(1));

        mfem::Array<mfem::Vector*> rhs(2);
        rhs[0] = &mms_residual.GetBlock(0);
        rhs[1] = &mms_residual.GetBlock(1);

        auto B = CustomBlockNonlinearForm(fespaces);
        B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Eringen));
        B.SetEssentialBC(ess_bdr, rhs);

        auto cns = CustomNewtonSolver();
        cns.SetOperator(B);
        cns.SetRelTol(1e-16); // Due to huge starting residual
        cns.SetAbsTol(1e-11);
        cns.SetMaxIter(30);
        cns.SetPrintLevel(0);
        cns.Mult(mms_residual, x);

        num_elements[i] = u_space.GetNE();
        errors[i] = ComputeTotalError(x.GetBlock(0), u_exact) + ComputeTotalError(x.GetBlock(1), phi_exact);
    }

    for (int i=0; i<num_meshes-1; i++)
    {
        REQUIRE(((errors[i+1] < errors[i]) && (errors[i] < 1e-4)));
    }
    
    #ifdef OUTPUT_MICROMORPHIC_MOMS_ERROR

        std::ofstream num_elements_file("../../results/MoMS/Fung_MoMS_NE.csv");
        num_elements_file << "# Number of elements for each MoMS simulation\n";
        for (int i=0; i<num_elements.Size(); i++)
        {
            num_elements_file << num_elements[i] << "\n";
        }
        num_elements_file.close();

        std::ofstream error_file("../../results/MoMS/Fung_Eringen_MoMS_error_convergence.csv");
        error_file << "# Convergence of MoMS error\n";
        for (int i=0; i<errors.Size(); i++)
        {
            error_file << errors[i] << "\n";
        }
        error_file.close();

    #endif
}

TEST_CASE("Micromorphic Fung Physical 2-D Gradient Matrix Finite-Difference Verification")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Physical));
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

    std::cout << block_offsets[1] << " " << I << " " << J << "\n";

    REQUIRE_THAT((max_error/std::abs(fd_grad(I,J))), Catch::Matchers::WithinAbs(0., 1e-6));
}

TEST_CASE("Micromorphic Fung Physical 3-D Gradient Matrix Finite-Difference Verification")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f, A7f, A8f, A9f, A10f, A11f, 
                            A12f, A13f, A14f, A15f, A16f, A17f, A18f, A19f, A20f, A21f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Physical));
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

TEST_CASE("Physical Micromorphic Fung 2-D Quadrilateral Nonlinear MoMS Solve")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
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
    ManufactureMicromorphicBLMResidual<NonlinearFormulation::Physical, MaterialDescription::MicromorphicFung>
                                        (fespaces, material, mms_residual.GetBlock(0));
    ManufactureMicromorphicBAMResidual<NonlinearFormulation::Physical>(fespaces, material, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2025);
    std::uniform_real_distribution<> dist(0.95, 1.05); // Random solution 5% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*dist(gen);}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*dist(gen);}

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
    SetBoundaryConditionValues(u_exact, u_bc_dofs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Physical));
    B.SetEssentialBC(ess_bdr, rhs);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-16); // Due to huge starting residual
    cns.SetAbsTol(1e-11);
    cns.SetMaxIter(30);
    cns.SetPrintLevel(1);
    cns.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-7));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-6));

    #ifdef OUTPUT_MICROMORPHIC_MOMS_ERROR

        mfem::GridFunction u, phi;
        u.MakeRef(&u_space, x.GetBlock(0), 0);
        phi.MakeRef(&phi_space, x.GetBlock(1), 0);

        auto u_error = mfem::GridFunction(&u_space);
        for (int i=0; i<u.Size(); i++) {u_error[i] = std::abs(u_exact[i] - u[i]);}

        auto phi_error = mfem::GridFunction(&phi_space);
        for (int i=0; i<phi.Size(); i++) {phi_error[i] = std::abs(phi_exact[i] - phi[i]);}
        
        auto Forbenius_phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, 1);
        auto Forbenius_phi_error = mfem::GridFunction(&Forbenius_phi_space);
        CalcForbeniusNorm(phi_error, Forbenius_phi_error);

        std::ofstream file("../../results/MoMS/physical_Fung_field_error.vtk");
        file.precision(16);
        mesh.PrintVTK(file, 0);
        u_error.SaveVTK(file, "u_error", 0);
        phi_error.SaveVTK(file, "phi_error", 0);
        Forbenius_phi_error.SaveVTK(file, "Forbenius_phi_error", 0);
        file.close();

    #endif
}

TEST_CASE("Physical Micromorphic Fung 2-D Triangle Nonlinear MoMS Solve")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    ManufactureMicromorphicBLMResidual<NonlinearFormulation::Physical, MaterialDescription::MicromorphicFung>
                                        (fespaces, material, mms_residual.GetBlock(0));
    ManufactureMicromorphicBAMResidual<NonlinearFormulation::Physical>(fespaces, material, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    // Create the initial guess based on the perturbed exact solution
    std::mt19937 gen(2025);
    std::uniform_real_distribution<> dist(0.95, 1.05); // Random solution 5% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*dist(gen);}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*dist(gen);}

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
    SetBoundaryConditionValues(u_exact, u_bc_dofs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Physical));
    B.SetEssentialBC(ess_bdr, rhs);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-16); // Due to huge starting residual
    cns.SetAbsTol(1e-11);
    cns.SetMaxIter(30);
    cns.SetPrintLevel(1);
    cns.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-7));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-6));
}

TEST_CASE("Micromorphic Physical Fung MoMS Convergence")
{
    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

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
        ManufactureMicromorphicBLMResidual<NonlinearFormulation::Physical, MaterialDescription::MicromorphicFung>
                                            (fespaces, material, mms_residual.GetBlock(0));
        ManufactureMicromorphicBAMResidual<NonlinearFormulation::Physical>(fespaces, material, mms_residual.GetBlock(1));

        auto x = mfem::BlockVector(block_offsets);
        x = 0.;
        x.SyncToBlocks();
        x.SyncFromBlocks();

        // Create the initial guess based on the perturbed exact solution
        std::mt19937 gen(2025);
        std::uniform_real_distribution<> dist(0.99, 1.01); // Random solution 1% off
        
        for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*dist(gen);}
        for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*dist(gen);}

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
        SetBoundaryConditionValues(u_exact, u_bc_dofs, x.GetBlock(0));
        SetBoundaryConditionValues(phi_exact, phi_bc_dofs, x.GetBlock(1));

        mfem::Array<mfem::Vector*> rhs(2);
        rhs[0] = &mms_residual.GetBlock(0);
        rhs[1] = &mms_residual.GetBlock(1);

        auto B = CustomBlockNonlinearForm(fespaces);
        B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Physical));
        B.SetEssentialBC(ess_bdr, rhs);

        auto cns = CustomNewtonSolver();
        cns.SetOperator(B);
        cns.SetRelTol(1e-16); // Due to huge starting residual
        cns.SetAbsTol(1e-11);
        cns.SetMaxIter(30);
        cns.SetPrintLevel(0);
        cns.Mult(mms_residual, x);

        num_elements[i] = u_space.GetNE();
        errors[i] = ComputeTotalError(x.GetBlock(0), u_exact) + ComputeTotalError(x.GetBlock(1), phi_exact);
    }

    for (int i=0; i<num_meshes-1; i++)
    {
        REQUIRE(((errors[i+1] < errors[i]) && (errors[i] < 1e-4)));
    }

    #ifdef OUTPUT_MICROMORPHIC_MOMS_ERROR

        std::ofstream error_file("../../results/MoMS/Fung_physical_MoMS_error_convergence.csv");
        error_file << "# Convergence of MoMS error\n";
        for (int i=0; i<errors.Size(); i++)
        {
            error_file << errors[i] << "\n";
        }
        error_file.close();

    #endif
}
