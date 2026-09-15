#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestMaterialProperties.hpp"

TEST_CASE("Mindlin's Isotropic Micromorphic Linear Elasticity 2-D Quadrilateral Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);
    
    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare0.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Mindlin, 2>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Mindlin, 2>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Mindlin's Isotropic Micromorphic Linear Elasticity 2-D Triangle Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/TriangleUnitSquare.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Mindlin, 2>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Mindlin, 2>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Mindlin's Isotropic Micromorphic Linear Elasticity 3-D Hexehedral Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/HexehedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Mindlin, 3>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Mindlin, 3>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Mindlin's Isotropic Micromorphic Linear Elasticity 3-D Tetrahedral Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    std::string MeshFile = "../../tests/meshes/TetrahedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Mindlin, 3>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Mindlin, 3>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Mindlin, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Eringen's Isotropic Micromorphic Linear Elasticity 2-D Quadrilateral Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Eringen, 2>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Eringen, 2>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Eringen's Isotropic Micromorphic Linear Elasticity 2-D Triangle Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Eringen, 2>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Eringen, 2>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Eringen's Isotropic Micromorphic Linear Elasticity 3-D Hexehedral Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/HexehedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Eringen, 3>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Eringen, 3>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

TEST_CASE("Eringen's Isotropic Micromorphic Linear Elasticity 3-D Tetrahedral Global Assembly Solve")
{
    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../../tests/meshes/TetrahedralUnitCube.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    // Need 3rd order elements to represent manufactured micro displacement gradient field exactly
    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    // Need 2nd order elements to represent manufactured micro displacement gradient field exactly 
    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.0;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.0;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    mfem::Array<int> BoundaryFlags({1,1,1,1,1,1}), uDirichletBCDOFs, phiDirichletBCDOFs;
    u_space.GetEssentialTrueDofs(BoundaryFlags, uDirichletBCDOFs);
    phi_space.GetEssentialTrueDofs(BoundaryFlags, phiDirichletBCDOFs);

    auto u_exact = mfem::GridFunction(&u_space);
    ComputeExactDisplacements(u_exact);

    auto phi_exact = mfem::GridFunction(&phi_space);
    ComputeExactMicroDisplacementGradients(phi_exact);

    SetBoundaryConditionValues(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    SetBoundaryConditionValues(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Manufacturef<LinearFormulation::Eringen, 3>(&u_space, material, b.GetBlock(0));
    ManufacturePsi<LinearFormulation::Eringen, 3>(&phi_space, material, b.GetBlock(1));

    auto a1 = mfem::BilinearForm(&u_space);
    a1.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopLeft)); 
    a1.Assemble();
    a1.Finalize();

    auto a2 = mfem::MixedBilinearForm(&phi_space, &u_space); 
    a2.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::TopRight)); 
    a2.Assemble();
    a2.Finalize();

    auto a3 = mfem::MixedBilinearForm(&u_space, &phi_space);
    a3.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomLeft)); 
    a3.Assemble();
    a3.Finalize();

    auto a4 = mfem::BilinearForm(&phi_space);
    a4.AddDomainIntegrator(new MicromorphicIsotropicLinearIntegrator(material, 
                            LinearFormulation::Eringen, Block::BottomRight));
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

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}
