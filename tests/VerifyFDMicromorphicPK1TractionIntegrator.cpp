#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"

TEST_CASE("PK1 Micromorphic Traction Integrator Residual Verification")
{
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

    auto r = mfem::BlockVector(block_offsets);
    r = 0.;

    auto FDMPK1TI = new FDMicromorphicPK1TractionIntegrator();

    auto T = mfem::VectorConstantCoefficient(mfem::Vector({1., 2.}));
    FDMPK1TI->SetTractionCoefficient(&T, 0, false);

    auto DT = mfem::VectorConstantCoefficient(mfem::Vector({0.1, 0.2, 0.3, 0.4}));
    FDMPK1TI->SetTractionCoefficient(&DT, 1, false);

    auto right_edge = mfem::Array<int>({0, 1, 0, 0});

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddBoundaryIntegrator(FDMPK1TI, right_edge); // Takes ownership of integrator pointer
    B.Mult(x, r);

    // x force traction components
    REQUIRE_THAT(r.GetBlock(0)[1], Catch::Matchers::WithinAbs((-1./6.), 1e-10));
    REQUIRE_THAT(r.GetBlock(0)[2], Catch::Matchers::WithinAbs((-1./6.), 1e-10));
    REQUIRE_THAT(r.GetBlock(0)[5], Catch::Matchers::WithinAbs((-2./3.), 1e-10));
    
    // y force traction components
    REQUIRE_THAT(r.GetBlock(0)[10], Catch::Matchers::WithinAbs((-1./3.), 1e-10));
    REQUIRE_THAT(r.GetBlock(0)[11], Catch::Matchers::WithinAbs((-1./3.), 1e-10));
    REQUIRE_THAT(r.GetBlock(0)[14], Catch::Matchers::WithinAbs((-4./3.), 1e-10));

    // xx double traction component
    REQUIRE_THAT(r.GetBlock(1)[1], Catch::Matchers::WithinAbs((-1./20.), 1e-10));
    REQUIRE_THAT(r.GetBlock(1)[2], Catch::Matchers::WithinAbs((-1./20.), 1e-10));

    // xy double traction component
    REQUIRE_THAT(r.GetBlock(1)[5], Catch::Matchers::WithinAbs((-1./10.), 1e-10));
    REQUIRE_THAT(r.GetBlock(1)[6], Catch::Matchers::WithinAbs((-1./10.), 1e-10));

    // yx double traction component
    REQUIRE_THAT(r.GetBlock(1)[9], Catch::Matchers::WithinAbs((-3./20.), 1e-10));
    REQUIRE_THAT(r.GetBlock(1)[10], Catch::Matchers::WithinAbs((-3./20.), 1e-10));
    
    // yy double traction component
    REQUIRE_THAT(r.GetBlock(1)[13], Catch::Matchers::WithinAbs((-1./5.), 1e-10));
    REQUIRE_THAT(r.GetBlock(1)[14], Catch::Matchers::WithinAbs((-1./5.), 1e-10));
}
