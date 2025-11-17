#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include <random>

auto lambda = mfem::ConstantCoefficient(100.);
auto mu = mfem::ConstantCoefficient(200.);

// Mindlin-specific material properties 
auto b1 = mfem::ConstantCoefficient(90.);
auto b2 = mfem::ConstantCoefficient(150.);
auto b3 = mfem::ConstantCoefficient(120.);
auto g1 = mfem::ConstantCoefficient(40.);
auto g2 = mfem::ConstantCoefficient(80.);
auto A1 = mfem::ConstantCoefficient(4.);
auto A2 = mfem::ConstantCoefficient(5.);
auto A3 = mfem::ConstantCoefficient(8.);
auto A4 = mfem::ConstantCoefficient(7.);
auto A5 = mfem::ConstantCoefficient(3.);
auto A8 = mfem::ConstantCoefficient(9.);
auto A10 = mfem::ConstantCoefficient(20.);
auto A11 = mfem::ConstantCoefficient(12.);
auto A13 = mfem::ConstantCoefficient(10.);
auto A14 = mfem::ConstantCoefficient(11.);
auto A15 = mfem::ConstantCoefficient(13.);

// Eringen-specific material properties 
auto eta = mfem::ConstantCoefficient(90.);
auto nu = mfem::ConstantCoefficient(120.);
auto kappa = mfem::ConstantCoefficient(150.);
auto tau = mfem::ConstantCoefficient(40.);
auto sigma = mfem::ConstantCoefficient(80.);
auto tau1 = mfem::ConstantCoefficient(3.);
auto tau2 = mfem::ConstantCoefficient(4.);
auto tau3 = mfem::ConstantCoefficient(7.);
auto tau4 = mfem::ConstantCoefficient(9.);
auto tau5 = mfem::ConstantCoefficient(5.);
auto tau6 = mfem::ConstantCoefficient(8.);
auto tau7 = mfem::ConstantCoefficient(20.);
auto tau8 = mfem::ConstantCoefficient(12.);
auto tau9 = mfem::ConstantCoefficient(13.);
auto tau10 = mfem::ConstantCoefficient(10.);
auto tau11 = mfem::ConstantCoefficient(11.);

TEST_CASE("Mindlin's Isotropic Micromorphic Linear Elasticity 2-D Quadrilateral Global Assembly Solve")
{
    MicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProperties(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);
    
    std::string MeshFile = "../../tests/meshes/QuadrilateralUnitSquare.msh";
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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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
    MicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProperties(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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
    MicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProperties(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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
    MicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProperties(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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
    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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
    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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

    PopulateBoundaryVals(u_exact, uDirichletBCDOFs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phiDirichletBCDOFs, x.GetBlock(1));

    Populatef(&u_space, MicroMat, b.GetBlock(0));
    PopulatePsi(&phi_space, MicroMat, b.GetBlock(1));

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
    GSC.AddBoundaryConditionVDofs(uDirichletBCDOFs, 0);
    GSC.AddBoundaryConditionVDofs(phiDirichletBCDOFs, 1);
    GSC.CondenseGlobalLinearSystem();

    auto UMF = mfem::UMFPackSolver(GSC.GetStiffnessMatrix(), true);
    UMF.Mult(GSC.GetRightHandSideVector(), GSC.GetSolutionVector());
    GSC.RecoverGlobalSolution();

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 1e-8));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 1e-8));
}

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
    ComputeExactFiniteDeformationBLMResidual(&u_space, MicroMat, mms_residual.GetBlock(0));
    ComputeExactFiniteDeformationBAMResidual(&phi_space, MicroMat, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    ess_bdr_u = 1;

    mfem::Array<int> ess_bdr_phi(mesh.bdr_attributes.Max());
    ess_bdr_phi = 1;

    mfem::Array<int> u_bc_dofs, phi_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);
    phi_space.GetEssentialTrueDofs(ess_bdr_phi, phi_bc_dofs);

    // Create the initial guess based on the perturbed exact solution
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dist(-0.08, 0.08); // Random solution 8% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*(1.+dist(gen));}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*(1.+dist(gen));}

    // Overwrite boundary dofs with the exact solution
    PopulateBoundaryVals(u_exact, u_bc_dofs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Array<int>*> ess_bdr(2);
    ess_bdr[0] = &ess_bdr_u;
    ess_bdr[1] = &ess_bdr_phi;

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = mfem::BlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBC(ess_bdr, rhs);

    auto GMRES_solver = mfem::GMRESSolver();
    GMRES_solver.iterative_mode = false;
    GMRES_solver.SetKDim(400);
    GMRES_solver.SetRelTol(1e-10);
    GMRES_solver.SetAbsTol(1e-12);
    GMRES_solver.SetMaxIter(40000);
    GMRES_solver.SetPrintLevel(0);

    auto newton_solver = mfem::NewtonSolver();
    newton_solver.iterative_mode = true;
    newton_solver.SetOperator(B);
    newton_solver.SetSolver(GMRES_solver);
    newton_solver.SetRelTol(1e-12);
    newton_solver.SetAbsTol(1e-10);
    newton_solver.SetMaxIter(100);
    newton_solver.SetPrintLevel(0);
    newton_solver.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 5e-5));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 5e-5));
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
    ComputeExactFiniteDeformationBLMResidual(&u_space, MicroMat, mms_residual.GetBlock(0));
    ComputeExactFiniteDeformationBAMResidual(&phi_space, MicroMat, mms_residual.GetBlock(1));

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    x.SyncToBlocks();
    x.SyncFromBlocks();

    mfem::Array<int> ess_bdr_u(mesh.bdr_attributes.Max());
    ess_bdr_u = 1;

    mfem::Array<int> ess_bdr_phi(mesh.bdr_attributes.Max());
    ess_bdr_phi = 1;

    mfem::Array<int> u_bc_dofs, phi_bc_dofs;
    u_space.GetEssentialTrueDofs(ess_bdr_u, u_bc_dofs);
    phi_space.GetEssentialTrueDofs(ess_bdr_phi, phi_bc_dofs);

    // Create the initial guess based on the perturbed exact solution
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dist(-0.08, 0.08); // Random solution 8% off
    
    for (int i=0; i<u_exact.Size(); i++) {x.GetBlock(0)[i] = u_exact[i]*(1.+dist(gen));}
    for (int j=0; j<phi_exact.Size(); j++) {x.GetBlock(1)[j] = phi_exact[j]*(1.+dist(gen));}

    // Overwrite boundary dofs with the exact solution
    PopulateBoundaryVals(u_exact, u_bc_dofs, x.GetBlock(0));
    PopulateBoundaryVals(phi_exact, phi_bc_dofs, x.GetBlock(1));

    mfem::Array<mfem::Array<int>*> ess_bdr(2);
    ess_bdr[0] = &ess_bdr_u;
    ess_bdr[1] = &ess_bdr_phi;

    mfem::Array<mfem::Vector*> rhs(2);
    rhs[0] = &mms_residual.GetBlock(0);
    rhs[1] = &mms_residual.GetBlock(1);

    auto B = mfem::BlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBC(ess_bdr, rhs);

    auto GMRES_solver = mfem::GMRESSolver();
    GMRES_solver.iterative_mode = false;
    GMRES_solver.SetKDim(400);
    GMRES_solver.SetRelTol(1e-10);
    GMRES_solver.SetAbsTol(1e-12);
    GMRES_solver.SetMaxIter(40000);
    GMRES_solver.SetPrintLevel(0);

    auto newton_solver = mfem::NewtonSolver();
    newton_solver.iterative_mode = true;
    newton_solver.SetOperator(B);
    newton_solver.SetSolver(GMRES_solver);
    newton_solver.SetRelTol(1e-12);
    newton_solver.SetAbsTol(1e-10);
    newton_solver.SetMaxIter(100);
    newton_solver.SetPrintLevel(0);
    newton_solver.Mult(mms_residual, x);

    REQUIRE_THAT(ComputeTotalError(x.GetBlock(0), u_exact), Catch::Matchers::WithinAbs(0., 5e-5));
    REQUIRE_THAT(ComputeTotalError(x.GetBlock(1), phi_exact), Catch::Matchers::WithinAbs(0., 5e-5));
}
