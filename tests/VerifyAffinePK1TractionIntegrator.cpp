#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "affine.hpp"

TEST_CASE("Affine PK1 Traction Integrator Residual Verification")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";      
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto x = mfem::GridFunction(&u_space);
    x = 0.;

    auto r = mfem::GridFunction(&u_space);
    r = 0.;

    auto PK1TI = new AffinePK1TractionIntegrator();
    auto T = mfem::VectorConstantCoefficient(mfem::Vector({1., 2.}));
    PK1TI->SetTractionCoefficient(&T, false);

    auto right_edge = mfem::Array<int>({0, 1, 0, 0});

    auto B = CustomNonlinearForm(u_space);
    B.AddBoundaryIntegrator(PK1TI, right_edge); // Takes ownership of integrator pointer
    B.Mult(x, r);

    // x force traction components
    REQUIRE_THAT(r[1], Catch::Matchers::WithinAbs((-1./6.), 1e-10));
    REQUIRE_THAT(r[2], Catch::Matchers::WithinAbs((-1./6.), 1e-10));
    REQUIRE_THAT(r[5], Catch::Matchers::WithinAbs((-2./3.), 1e-10));
    
    // y force traction components
    REQUIRE_THAT(r[10], Catch::Matchers::WithinAbs((-1./3.), 1e-10));
    REQUIRE_THAT(r[11], Catch::Matchers::WithinAbs((-1./3.), 1e-10));
    REQUIRE_THAT(r[14], Catch::Matchers::WithinAbs((-4./3.), 1e-10));
}
