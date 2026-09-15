#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestMaterialProperties.hpp"

// NOTE: partial assembly is currently implemented for Mindlin's formulation ONLY

TEST_CASE("Top Left Micromorphic Partial Assembly Mult 2-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 3rd order space here is arbitrary
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Populate the displacement field 
    mfem::GridFunction u(&u_space);
    ComputeExactDisplacements(u);
    
    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b1(u_space.GetVSize());    
    b1 = 0.;
    {
        auto a1 = mfem::BilinearForm(&u_space);
        a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                    LinearFormulation::Mindlin, Block::TopLeft)); 
        a1.Assemble();
        a1.Finalize();
        a1.Mult(u, b1);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b1_PA(u_space.GetVSize());
    b1_PA = 0.;
    {
        auto a1_PA = mfem::BilinearForm(&u_space);
        a1_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,
                                    LinearFormulation::Mindlin, Block::TopLeft)); 
        a1_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a1_PA.Assemble();
        a1_PA.Mult(u, b1_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b1, b1_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Top Right Micromorphic Partial Assembly Mult 2-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 3rd order space here is arbitrary
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);
    
    // 2nd order space here is arbitrary
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    // Populate the micro displacement gradient field
    mfem::GridFunction phi(&phi_space);
    ComputeExactMicroDisplacementGradients(phi);

    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b2(u_space.GetVSize());
    b2 = 0.;
    {
        auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
        a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,  LinearFormulation::Mindlin, Block::TopRight)); 
        a2.Assemble();
        a2.Finalize();
        a2.Mult(phi, b2);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b2_PA(u_space.GetVSize());
    b2_PA = 0.;
    {
        auto a2_PA = mfem::MixedBilinearForm(&phi_space, &u_space);
        a2_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                    LinearFormulation::Mindlin, Block::TopRight));
        a2_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a2_PA.Assemble();
        a2_PA.Mult(phi, b2_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b2, b2_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Bottom Left Micromorphic Partial Assembly Mult 2-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 3rd order space here is arbitrary
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // 2nd order space here is arbitrary
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    // Populate the displacement field
    mfem::GridFunction u(&u_space);
    ComputeExactDisplacements(u);

    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b3(phi_space.GetVSize());
    b3 = 0.;
    {
        auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
        a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,  
                                LinearFormulation::Mindlin, Block::BottomLeft)); 
        a3.Assemble();
        a3.Finalize();
        a3.Mult(u, b3);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b3_PA(phi_space.GetVSize());
    b3_PA = 0.;
    {
        auto a3_PA = mfem::MixedBilinearForm(&u_space, &phi_space);
        a3_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,  
                                    LinearFormulation::Mindlin, Block::BottomLeft));
        a3_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a3_PA.Assemble();
        a3_PA.Mult(u, b3_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b3, b3_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Bottom Right Micromorphic Partial Assembly Mult 2-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 2nd order space here is arbitrary
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    // Populate the micro displacement gradient field
    mfem::GridFunction phi(&phi_space);
    ComputeExactMicroDisplacementGradients(phi);

    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b4(phi_space.GetVSize());
    b4 = 0.;
    {
        auto a4 = mfem::BilinearForm(&phi_space);
        a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,  
                                LinearFormulation::Mindlin, Block::BottomRight));
        a4.Assemble();
        a4.Finalize();
        a4.Mult(phi, b4);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b4_PA(phi_space.GetVSize());
    b4_PA = 0.;
    {
        auto a4_PA = mfem::BilinearForm(&phi_space);
        a4_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,
                                    LinearFormulation::Mindlin, Block::BottomRight));
        a4_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a4_PA.Assemble();
        a4_PA.Mult(phi, b4_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b4, b4_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Top Left Micromorphic Partial Assembly Mult 3-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/HexehedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 2rd order space here is arbitrary
    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Populate the displacement field
    mfem::GridFunction u(&u_space);
    ComputeExactDisplacements(u);

    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b1(u_space.GetVSize());    
    b1 = 0.;
    {
        auto a1 = mfem::BilinearForm(&u_space);
        a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                    LinearFormulation::Mindlin, Block::TopLeft)); 
        a1.Assemble();
        a1.Finalize();
        a1.Mult(u, b1);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b1_PA(u_space.GetVSize());
    b1_PA = 0.;
    {
        auto a1_PA = mfem::BilinearForm(&u_space);
        a1_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                    LinearFormulation::Mindlin, Block::TopLeft)); 
        a1_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a1_PA.Assemble();
        a1_PA.Mult(u, b1_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b1, b1_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Top Right Micromorphic Partial Assembly Mult 3-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/HexehedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 2rd order space here is arbitrary
    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);
    
    // 1st order space here is arbitrary
    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    // Populate the micro displacement gradient field
    mfem::GridFunction phi(&phi_space);
    ComputeExactMicroDisplacementGradients(phi);

    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b2(u_space.GetVSize());
    b2 = 0.;
    {
        auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
        a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                LinearFormulation::Mindlin, Block::TopRight)); 
        a2.Assemble();
        a2.Finalize();
        a2.Mult(phi, b2);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b2_PA(u_space.GetVSize());
    b2_PA = 0.;
    {
        auto a2_PA = mfem::MixedBilinearForm(&phi_space, &u_space);
        a2_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                    LinearFormulation::Mindlin, Block::TopRight));
        a2_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a2_PA.Assemble();
        a2_PA.Mult(phi, b2_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b2, b2_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}
TEST_CASE("Bottom Left Micromorphic Partial Assembly Mult 3-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/HexehedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 2rd order space here is arbitrary
    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // 1st order space here is arbitrary
    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    // Populate the displacement field
    mfem::GridFunction u(&u_space);
    ComputeExactDisplacements(u);

    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b3(phi_space.GetVSize());
    b3 = 0.;
    {
        auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
        a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                LinearFormulation::Mindlin, Block::BottomLeft)); 
        a3.Assemble();
        a3.Finalize();
        a3.Mult(u, b3);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b3_PA(phi_space.GetVSize());
    b3_PA = 0.;
    {
        auto a3_PA = mfem::MixedBilinearForm(&u_space, &phi_space);
        a3_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                    LinearFormulation::Mindlin, Block::BottomLeft));
        a3_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a3_PA.Assemble();
        a3_PA.Mult(u, b3_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b3, b3_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Bottom Right Micromorphic Partial Assembly Mult 3-D")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/HexehedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // 1st order space here is arbitrary
    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    // Populate the micro displacement gradient field
    mfem::GridFunction phi(&phi_space);
    ComputeExactMicroDisplacementGradients(phi);

    // Matrix-vector multiplication between x and globally assembled operator
    mfem::Vector b4(phi_space.GetVSize());
    b4 = 0.;
    {
        auto a4 = mfem::BilinearForm(&phi_space);
        a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                LinearFormulation::Mindlin, Block::BottomRight));
        a4.Assemble();
        a4.Finalize();
        a4.Mult(phi, b4);
    }

    // Matrix-vector multiplication between x and partially assembled operator
    mfem::Vector b4_PA(phi_space.GetVSize());
    b4_PA = 0.;
    {
        auto a4_PA = mfem::BilinearForm(&phi_space);
        a4_PA.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                                    LinearFormulation::Mindlin, Block::BottomRight));
        a4_PA.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        a4_PA.Assemble();
        a4_PA.Mult(phi, b4_PA);
    }

    REQUIRE_THAT(ComputeTotalError(b4, b4_PA), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("2-D Quadrilateral Micromorphic Partial Assembly Solve")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 5th order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 4th order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    auto b = mfem::BlockVector(block_offsets);
    auto negative_x = mfem::BlockVector(block_offsets);

    x.GetBlock(0) = 0.;
    x.GetBlock(1) = 0.;
    x.SyncFromBlocks();
    b.GetBlock(0) = 0.;
    b.GetBlock(1) = 0.;
    b.SyncFromBlocks();
    negative_x.GetBlock(0) = 0.;
    negative_x.GetBlock(1) = 0.;
    negative_x.SyncFromBlocks();

    mfem::Array<int> uBCDOFs, phiBCDOFs, BoundaryFlags({1,1,1,1});
    u_space.GetEssentialTrueDofs(BoundaryFlags, uBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiBCDOFs);

    mfem::Array<int> GlobalBCDOFs(uBCDOFs.Size() + phiBCDOFs.Size());
    int offset = uBCDOFs.Size();
    int u_size = u_space.GetVSize();
    for (int i=0; i<uBCDOFs.Size(); i++) {GlobalBCDOFs[i] = uBCDOFs[i];}
    for (int i=0; i<phiBCDOFs.Size(); i++) {GlobalBCDOFs[i + offset] = u_size + phiBCDOFs[i];}

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiBCDOFs, x.GetBlock(1));
    x.SyncFromBlocks();

    for (int i=0; i<block_offsets[2]; i++) {negative_x[i] = -x[i];}
    negative_x.SyncFromBlocks();

    Manufacturef<LinearFormulation::Mindlin, 2>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Mindlin, 2>(&phi_space, material, b.GetBlock(1));
    b.SyncFromBlocks();

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,
                            LinearFormulation::Mindlin, Block::TopLeft)); 
    a1.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a1.Assemble();
    
    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,
                            LinearFormulation::Mindlin, Block::TopRight)); 
    a2.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a2.Assemble();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomLeft)); 
    a3.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a3.Assemble();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomRight));
    a4.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a4.Assemble();

    auto A = mfem::BlockOperator(block_offsets);
    A.SetBlock(0, 0, &a1);
    A.SetBlock(0, 1, &a2);
    A.SetBlock(1, 0, &a3);
    A.SetBlock(1, 1, &a4);

    A.AddMult(negative_x, b); // Subtract essential boundary conditions
    b.SyncToBlocks();

    // Essential boundary conditions have to be reset
    for (int i=0; i<uBCDOFs.Size(); i++) {b.GetBlock(0)[uBCDOFs[i]] = x.GetBlock(0)[uBCDOFs[i]];}
    for (int i=0; i<phiBCDOFs.Size(); i++) {b.GetBlock(1)[phiBCDOFs[i]] = x.GetBlock(1)[phiBCDOFs[i]];}
    b.SyncFromBlocks();

    mfem::ConstrainedOperator a1_constrained(&a1, uBCDOFs);
    mfem::RectangularConstrainedOperator a2_constrained(&a2, phiBCDOFs, uBCDOFs);
    mfem::RectangularConstrainedOperator a3_constrained(&a3, uBCDOFs, phiBCDOFs);
    mfem::ConstrainedOperator a4_constrained(&a4, phiBCDOFs);

    auto A_constrained = mfem::BlockOperator(block_offsets);
    A_constrained.SetBlock(0, 0, &a1_constrained);
    A_constrained.SetBlock(0, 1, &a2_constrained);
    A_constrained.SetBlock(1, 0, &a3_constrained);
    A_constrained.SetBlock(1, 1, &a4_constrained);

    auto a1_diag = mfem::Vector(u_space.GetVSize());
    auto a4_diag = mfem::Vector(phi_space.GetVSize());
    auto GlobalDiag = mfem::Vector(block_offsets[2]);

    a1.AssembleDiagonal(a1_diag);
    a4.AssembleDiagonal(a4_diag);
    for (int i=0; i<a1_diag.Size(); i++) {GlobalDiag[i] = a1_diag[i];}
    for (int i=0; i<a4_diag.Size(); i++) {GlobalDiag[i+block_offsets[1]] = a4_diag[i];}

    auto preconditioner = mfem::OperatorJacobiSmoother(GlobalDiag, GlobalBCDOFs, 1.0);
    auto solver = mfem::GMRESSolver();
    solver.SetOperator(A_constrained);
    solver.SetKDim(100);
    solver.SetPreconditioner(preconditioner);
    solver.iterative_mode = true;
    solver.SetRelTol(1e-12);
    solver.SetAbsTol(1e-14);
    solver.SetMaxIter(1000);
    solver.SetPrintLevel(0);
    solver.Mult(b, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-6));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-6));
}

TEST_CASE("3-D Hexehedral Micromorphic Partial Assembly Solve")
{
    mfem::Device device("cpu");

    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/HexehedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 5th order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 4th order elements to represent manufactured micro displacement gradient field exactly 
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

    auto b = mfem::BlockVector(block_offsets);
    b.GetBlock(0) = 0.;
    b.GetBlock(1) = 0.;
    b.SyncFromBlocks();
    
    auto negative_x = mfem::BlockVector(block_offsets);
    negative_x.GetBlock(0) = 0.;
    negative_x.GetBlock(1) = 0.;
    negative_x.SyncFromBlocks();

    mfem::Array<int> uBCDOFs, phiBCDOFs, BoundaryFlags({1,1,1,1,1,1});
    u_space.GetEssentialTrueDofs(BoundaryFlags, uBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiBCDOFs);

    mfem::Array<int> GlobalBCDOFs(uBCDOFs.Size() + phiBCDOFs.Size());
    int offset = uBCDOFs.Size();
    for (int i=0; i<uBCDOFs.Size(); i++) {GlobalBCDOFs[i] = uBCDOFs[i];}
    for (int i=0; i<phiBCDOFs.Size(); i++) {GlobalBCDOFs[i + offset] = block_offsets[1] + phiBCDOFs[i];}

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiBCDOFs, x.GetBlock(1));
    x.SyncFromBlocks();

    for (int i=0; i<block_offsets[2]; i++) {negative_x[i] = -x[i];}
    negative_x.SyncToBlocks();

    Manufacturef<LinearFormulation::Mindlin, 3>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Mindlin, 3>(&phi_space, material, b.GetBlock(1));
    b.SyncFromBlocks();

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material,
                            LinearFormulation::Mindlin, Block::TopLeft)); 
    a1.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a1.Assemble();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopRight)); 
    a2.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a2.Assemble();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomLeft)); 
    a3.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a3.Assemble();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomRight));
    a4.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    a4.Assemble();

    auto A = mfem::BlockOperator(block_offsets);
    A.SetBlock(0, 0, &a1);
    A.SetBlock(0, 1, &a2);
    A.SetBlock(1, 0, &a3);
    A.SetBlock(1, 1, &a4);

    A.AddMult(negative_x, b); // Subtract essential boundary conditions
    b.SyncToBlocks();

    // Essential boundary conditions have to be reset
    for (int i=0; i<uBCDOFs.Size(); i++) {b.GetBlock(0)[uBCDOFs[i]] = x.GetBlock(0)[uBCDOFs[i]];}
    for (int i=0; i<phiBCDOFs.Size(); i++) {b.GetBlock(1)[phiBCDOFs[i]] = x.GetBlock(1)[phiBCDOFs[i]];}
    b.SyncFromBlocks();

    mfem::ConstrainedOperator a1_constrained(&a1, uBCDOFs);
    mfem::RectangularConstrainedOperator a2_constrained(&a2, phiBCDOFs, uBCDOFs);
    mfem::RectangularConstrainedOperator a3_constrained(&a3, uBCDOFs, phiBCDOFs);
    mfem::ConstrainedOperator a4_constrained(&a4, phiBCDOFs);

    auto A_constrained = mfem::BlockOperator(block_offsets);
    A_constrained.SetBlock(0, 0, &a1_constrained);
    A_constrained.SetBlock(0, 1, &a2_constrained);
    A_constrained.SetBlock(1, 0, &a3_constrained);
    A_constrained.SetBlock(1, 1, &a4_constrained);

    auto a1_diag = mfem::Vector(u_space.GetVSize());
    auto a4_diag = mfem::Vector(phi_space.GetVSize());
    auto GlobalDiag = mfem::Vector(block_offsets[2]);

    a1.AssembleDiagonal(a1_diag);
    a4.AssembleDiagonal(a4_diag);
    for (int i=0; i<a1_diag.Size(); i++) {GlobalDiag[i] = a1_diag[i];}
    for (int i=0; i<a4_diag.Size(); i++) {GlobalDiag[i+block_offsets[1]] = a4_diag[i];}

    auto preconditioner = mfem::OperatorJacobiSmoother(GlobalDiag, GlobalBCDOFs, 1.0);
    auto solver = mfem::GMRESSolver();
    solver.SetOperator(A_constrained);
    solver.SetKDim(100);
    solver.SetPreconditioner(preconditioner);
    solver.iterative_mode = true;
    solver.SetRelTol(1e-12);
    solver.SetAbsTol(1e-14);
    solver.SetMaxIter(1000);
    solver.SetPrintLevel(0);
    solver.Mult(b, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-6));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-6));
}
