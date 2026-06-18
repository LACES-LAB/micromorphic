#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestMaterialProperties.hpp"
#include <string>
#include <fstream>
#define _USE_MATH_DEFINES
#include <cmath>

TEST_CASE("Displacement Gradient")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda = 1.01; // Stretch in deformed coordinate x_1
    double theta = 5.;
    double cos_theta = std::cos(theta*M_PI/180.);
    double sin_theta = std::sin(theta*M_PI/180.);

    // Corresponds to rigid body rotation about the origin and stretch in deformed coordinate x_1
    mfem::GridFunction u(&u_space);
    u[0] = 0.;
    u[1] = lambda*cos_theta - 1.;
    u[2] = lambda*cos_theta - sin_theta - 1.;
    u[3] = -sin_theta;
    u[4] = 0.;
    u[5] = lambda*sin_theta;
    u[6] = lambda*sin_theta + cos_theta - 1.;
    u[7] = cos_theta - 1.;
    
    mfem::GridFunction disp_grad(&dg_space);
    CalcDispGrad(u, disp_grad);

    REQUIRE_THAT(disp_grad[0], Catch::Matchers::WithinAbs((lambda*cos_theta-1.), 1e-12));
    REQUIRE_THAT(disp_grad[1], Catch::Matchers::WithinAbs((-sin_theta), 1e-12));
    REQUIRE_THAT(disp_grad[2], Catch::Matchers::WithinAbs((lambda*sin_theta), 1e-12));
    REQUIRE_THAT(disp_grad[3], Catch::Matchers::WithinAbs((cos_theta-1.), 1e-12));
}

TEST_CASE("Linear Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    // Uniaxial extension
    double delta = 0.01;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[2] = u[1] = delta;
    
    mfem::GridFunction eps(&dg_space);
    CalcStrain(u, eps);

    REQUIRE_THAT(eps[0], Catch::Matchers::WithinAbs(delta, 1e-12));
    REQUIRE_THAT(eps[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[3], Catch::Matchers::WithinAbs(0., 1e-12));

    // Simple shear
    double gamma = 0.02;
    u = 0.;
    u[3] = u[2] = gamma;

    CalcStrain(u, eps);
    
    REQUIRE_THAT(eps[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT(eps[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(eps[2], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(eps[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Green-Lagrange Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    // Uniaxial extension
    double delta = 0.3;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[2] = u[1] = delta;
    
    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    REQUIRE_THAT(E[0], Catch::Matchers::WithinAbs((std::pow((delta+1.), 2)-1.)/2., 1e-12));
    REQUIRE_THAT(E[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(E[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(E[3], Catch::Matchers::WithinAbs(0., 1e-12));

    // Simple shear
    double gamma = 0.2;
    u = 0.;
    u[3] = u[2] = gamma;

    CalcGreenLagrangeStrain(u, E);
    
    REQUIRE_THAT(E[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT(E[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(E[2], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(E[3], Catch::Matchers::WithinAbs(std::pow(gamma, 2)/2., 1e-12));
}

TEST_CASE("Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double mu_c = mu.constant;
    double lambda_c = lambda.constant;

    double delta = 0.01;
    double gamma = 0.02;

    mfem::GridFunction eps(&dg_space);
    eps[0] = delta;
    eps[1] = gamma/2.; 
    eps[2] = gamma/2.;
    eps[3] = 0.;

    mfem::GridFunction sigma(&dg_space);
    CalcCauchyStress(eps, mu, lambda, sigma);

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(((2.*mu_c+lambda_c)*delta), 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs((mu_c*gamma), 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs((mu_c*gamma), 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs((lambda_c*delta), 1e-12));
}

TEST_CASE("Von-Mises Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);
    auto dg_scalar_space = mfem::FiniteElementSpace(&mesh, &dg_ec, 1);

    mfem::GridFunction sigma(&dg_tensor_space);
    sigma[0] = 1.2e5;
    sigma[1] = 4e4;
    sigma[2] = 4e4;
    sigma[3] = 8e4;

    // NEED TO REPLACE THE STRESS COMPONENTS

    mfem::GridFunction VMStress(&dg_scalar_space);
    CalcVonMisesStress(sigma, VMStress);

    double tmp = std::pow((sigma[0] - (sigma[0] + sigma[3])/dim), 2);
    tmp += std::pow(sigma[1], 2);
    tmp += std::pow(sigma[2], 2);
    tmp += std::pow((sigma[3] - (sigma[0] + sigma[3])/dim), 2);

    REQUIRE_THAT(VMStress[0], Catch::Matchers::WithinAbs(std::sqrt(3./2.*tmp), 1e-12));
}

TEST_CASE("Mindlin Relative Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    // Uniaxial extension with micro displacement gradient
    double delta = 0.01;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[8] = u[6] = u[4] = delta/2;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta/2.;

    mfem::GridFunction e(&dg_space);
    CalcMindlinRelativeStrain(u, phi, e);

    REQUIRE_THAT(e[0], Catch::Matchers::WithinAbs(delta/2., 1e-12));
    REQUIRE_THAT(e[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[3], Catch::Matchers::WithinAbs(0., 1e-12));

    // Simple shear with micro displacement gradient
    double gamma = 0.02;
    u = 0.;
    u[6] = u[3] = u[2] = gamma;
    u[8] = u[7] = u[5] = gamma/2.;

    phi = 0.;
    phi[7] = phi[6] = phi[5] = phi[4] = gamma/2.;

    CalcMindlinRelativeStrain(u, phi, e);

    REQUIRE_THAT(e[0], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(e[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Mindlin Double Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    // phi_xx and phi_yy linearly increase by amount dphi in x_1 and x_2 directions respectively
    double dphi = 0.01;
    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[0] = 0.;
    phi[2] = phi[1] = dphi;
    phi[15] = phi[14] = dphi;
    phi[13] = phi[12] = 0.;

    mfem::GridFunction K(&dg_space);
    CalcMindlinDoubleStrain(phi, K);

    REQUIRE_THAT(K[0], Catch::Matchers::WithinAbs(dphi, 1e-12));
    REQUIRE_THAT(K[1], Catch::Matchers::WithinAbs(0, 1e-12));
    REQUIRE_THAT(K[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[3], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[4], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[5], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[6], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[7], Catch::Matchers::WithinAbs(dphi, 1e-12));
}

TEST_CASE("Mindlin Symmetric Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double g1_c = g1.constant;
    double g2_c = g2.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    double delta = 0.01;
    double gamma = 0.02;

    mfem::GridFunction eps(&dg_space);
    eps[0] = delta;
    eps[1] = gamma/2.; 
    eps[2] = gamma/2.;
    eps[3] = 0.;

    mfem::GridFunction e(&dg_space);
    e[0] = delta/2.;
    e[1] = gamma/2.;
    e[2] = 0.;
    e[3] = 0.;

    mfem::GridFunction sigma(&dg_space);
    CalcMindlinCauchyStress(eps, e, MicroMat, sigma);

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(((2.*mu_c+lambda_c)*delta + (2.*g2_c+g1_c)*delta/2.), 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs((mu_c*gamma + g2_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs((mu_c*gamma + g2_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs((lambda_c*delta + g1_c*delta/2.), 1e-12));
}

TEST_CASE("Mindlin Relative Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double b1_c = b1.constant;
    double b2_c = b2.constant;
    double b3_c = b3.constant;
    double g1_c = g1.constant;
    double g2_c = g2.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);

    double delta = 0.01;
    double gamma = 0.02;

    mfem::GridFunction eps(&dg_space);
    eps[0] = delta;
    eps[1] = gamma/2.; 
    eps[2] = gamma/2.;
    eps[3] = 0.;

    mfem::GridFunction e(&dg_space);
    e[0] = delta/2.;
    e[1] = gamma/2.;
    e[2] = 0.;
    e[3] = 0.;

    mfem::GridFunction s(&dg_space);
    CalcMindlinRelativeStress(eps, e, MicroMat, s);

    REQUIRE_THAT(s[0], Catch::Matchers::WithinAbs(((g1_c+2.*g2_c)*delta + (b1_c+b2_c+b3_c)*delta/2.), 1e-12)); 
    REQUIRE_THAT(s[1], Catch::Matchers::WithinAbs((g2_c*gamma + b2_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(s[2], Catch::Matchers::WithinAbs((g2_c*gamma + b3_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(s[3], Catch::Matchers::WithinAbs((g1_c*delta + b1_c*delta/2.), 1e-12));
}

TEST_CASE("Mindlin Double Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    double A1_c = A1.constant;
    double A2_c = A2.constant;
    double A3_c = A3.constant;
    double A4_c = A4.constant;
    double A5_c = A5.constant;
    double A8_c = A8.constant;
    double A10_c = A10.constant;
    double A11_c = A11.constant;
    double A13_c = A13.constant;
    double A14_c = A14.constant;
    double A15_c = A15.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);
    double dphi= 0.02;
    mfem::GridFunction K(&dg_space);
    K = 0.;
    K[7] = K[0] = dphi;

    mfem::GridFunction S(&dg_space);
    CalcMindlinDoubleStress(K, MicroMat, S);

    double S_111 = (2.*A1_c + 2.*A2_c + A3_c + A4_c + 2.*A5_c + A8_c 
                    + A10_c + 2.*A11_c + A13_c + A14_c + A15_c)*dphi;
    double S_121 = (A2_c + A5_c + A8_c)*dphi;
    double S_211 = (A1_c + A4_c + A5_c)*dphi;
    double S_221 = (A1_c + A2_c + A3_c)*dphi;
    double S_112 = (A1_c + A2_c + A3_c)*dphi;
    double S_122 = (A1_c + A4_c + A5_c)*dphi;
    double S_212 = (A2_c + A5_c + A8_c)*dphi;
    double S_222 = (2.*A1_c + 2.*A2_c + A3_c + A4_c + 2.*A5_c + A8_c 
                    + A10_c + 2.*A11_c + A13_c + A14_c + A15_c)*dphi;

    REQUIRE_THAT(S[0], Catch::Matchers::WithinAbs(S_111, 1e-12));
    REQUIRE_THAT(S[1], Catch::Matchers::WithinAbs(S_121, 1e-12));
    REQUIRE_THAT(S[2], Catch::Matchers::WithinAbs(S_211, 1e-12));
    REQUIRE_THAT(S[3], Catch::Matchers::WithinAbs(S_221, 1e-12));
    REQUIRE_THAT(S[4], Catch::Matchers::WithinAbs(S_112, 1e-12));
    REQUIRE_THAT(S[5], Catch::Matchers::WithinAbs(S_122, 1e-12));
    REQUIRE_THAT(S[6], Catch::Matchers::WithinAbs(S_212, 1e-12));
    REQUIRE_THAT(S[7], Catch::Matchers::WithinAbs(S_222, 1e-12));
}

TEST_CASE("Eringen Relative Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    // Uniaxial extension with micro displacement gradient
    double delta = 0.01;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[8] = u[6] = u[4] = delta/2;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta/2.;

    mfem::GridFunction eps(&dg_space);
    CalcEringenRelativeStrain(u, phi, eps);

    REQUIRE_THAT(eps[0], Catch::Matchers::WithinAbs(delta*3./2., 1e-12));
    REQUIRE_THAT(eps[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[3], Catch::Matchers::WithinAbs(0., 1e-12));

    // Simple shear with micro displacement gradient
    double gamma = 0.02;
    u = 0.;
    u[6] = u[3] = u[2] = gamma;
    u[8] = u[7] = u[5] = gamma/2.;

    phi = 0.;
    phi[7] = phi[6] = phi[5] = phi[4] = gamma/2.;

    CalcEringenRelativeStrain(u, phi, eps);

    REQUIRE_THAT(eps[0], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(eps[2], Catch::Matchers::WithinAbs(gamma, 1e-12));
    REQUIRE_THAT(eps[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Eringen Double Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    // phi_xx and phi_yy linearly increase by amount dphi in x_1 and x_2 directions respectively
    double dphi = 0.01;
    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[0] = 0.;
    phi[2] = phi[1] = dphi;
    phi[15] = phi[14] = dphi;
    phi[13] = phi[12] = 0.;

    mfem::GridFunction gamma(&dg_space);
    CalcEringenDoubleStrain(phi, gamma);

    REQUIRE_THAT(gamma[0], Catch::Matchers::WithinAbs(dphi, 1e-12));
    REQUIRE_THAT(gamma[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(gamma[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(gamma[3], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(gamma[4], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(gamma[5], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(gamma[6], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(gamma[7], Catch::Matchers::WithinAbs(dphi, 1e-12));
}

TEST_CASE("Eringen Unsymmetric Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.01;
    double gamma = 0.02;

    mfem::GridFunction e(&dg_space);
    e[0] = delta;
    e[1] = gamma/2.; 
    e[2] = gamma/2.;
    e[3] = 0.;

    mfem::GridFunction eps(&dg_space);
    eps[0] = delta/2.;
    eps[1] = gamma/2.;
    eps[2] = 0.;
    eps[3] = 0.;

    mfem::GridFunction sigma(&dg_space);
    CalcEringenUnsymCauchyStress(e, eps, MicroMat, sigma);

    double sigma_11 = (2.*(mu_c+sigma_c)+(lambda_c+tau_c))*delta + (kappa_c+nu_c+eta_c)*delta/2.;
    double sigma_12 = (mu_c+sigma_c)*gamma + kappa_c*gamma/2.;
    double sigma_21 = (mu_c+sigma_c)*gamma + nu_c*gamma/2.;
    double sigma_22 = (lambda_c+tau_c)*delta + eta_c*delta/2.;

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(sigma_11, 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs(sigma_12, 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs(sigma_21, 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs(sigma_22, 1e-12));
}

TEST_CASE("Eringen Symmetric Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.01;
    double gamma = 0.02;

    mfem::GridFunction e(&dg_space);
    e[0] = delta;
    e[1] = gamma/2.; 
    e[2] = gamma/2.;
    e[3] = 0.;

    mfem::GridFunction eps(&dg_space);
    eps[0] = delta/2.;
    eps[1] = gamma/2.;
    eps[2] = 0.;
    eps[3] = 0.;

    mfem::GridFunction s(&dg_space);
    CalcEringenSymCauchyStress(e, eps, MicroMat, s);

    double s_11 = (2.*(mu_c+2.*sigma_c)+(lambda_c+2.*tau_c))*delta + (2.*(kappa_c+nu_c-sigma_c)+2.*eta_c-tau_c)*delta/2.;
    double s_12 = (mu_c+2.*sigma_c)*gamma + (kappa_c+nu_c-sigma_c)*gamma/2.;
    double s_21 = (mu_c+2.*sigma_c)*gamma + (kappa_c+nu_c-sigma_c)*gamma/2.;
    double s_22 = (lambda_c+2.*tau_c)*delta + (2.*eta_c-tau_c)*delta/2.;

    REQUIRE_THAT(s[0], Catch::Matchers::WithinAbs(s_11, 1e-12)); 
    REQUIRE_THAT(s[1], Catch::Matchers::WithinAbs(s_12, 1e-12)); 
    REQUIRE_THAT(s[2], Catch::Matchers::WithinAbs(s_21, 1e-12)); 
    REQUIRE_THAT(s[3], Catch::Matchers::WithinAbs(s_22, 1e-12));
}

TEST_CASE("Eringen Micro Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    double tau1_c = tau1.constant;
    double tau2_c = tau2.constant;
    double tau3_c = tau3.constant;
    double tau4_c = tau4.constant;
    double tau5_c = tau5.constant;
    double tau6_c = tau6.constant;
    double tau7_c = tau7.constant;
    double tau8_c = tau8.constant;
    double tau9_c = tau9.constant;
    double tau10_c = tau10.constant;
    double tau11_c = tau11.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);
    
    double dphi = 0.02;
    mfem::GridFunction gamma(&dg_space);
    gamma = 0.;
    gamma[7] = gamma[0] = dphi;

    mfem::GridFunction m(&dg_space);
    CalcEringenDoubleStress(gamma, MicroMat, m);

    // Index ordering kij
    double m_111 = (2.*tau1_c + 2.*tau2_c + tau3_c + tau4_c + 2.*tau5_c + tau6_c 
                    + tau7_c + 2.*tau8_c + tau9_c + tau10_c + tau11_c)*dphi;
    double m_112 = (tau2_c + tau5_c + tau6_c)*dphi;
    double m_121 = (tau1_c + tau4_c + tau5_c)*dphi;
    double m_122 = (tau1_c + tau2_c + tau3_c)*dphi;
    double m_211 = (tau1_c + tau2_c + tau3_c)*dphi;
    double m_212 = (tau1_c + tau4_c + tau5_c)*dphi;
    double m_221 = (tau2_c + tau5_c + tau6_c)*dphi;
    double m_222 = (2.*tau1_c + 2.*tau2_c + tau3_c + tau4_c + 2.*tau5_c + tau6_c 
                    + tau7_c + 2.*tau8_c + tau9_c + tau10_c + tau11_c)*dphi;

    REQUIRE_THAT(m[0], Catch::Matchers::WithinAbs(m_111, 1e-12));
    REQUIRE_THAT(m[1], Catch::Matchers::WithinAbs(m_112, 1e-12));
    REQUIRE_THAT(m[2], Catch::Matchers::WithinAbs(m_121, 1e-12));
    REQUIRE_THAT(m[3], Catch::Matchers::WithinAbs(m_122, 1e-12));
    REQUIRE_THAT(m[4], Catch::Matchers::WithinAbs(m_211, 1e-12));
    REQUIRE_THAT(m[5], Catch::Matchers::WithinAbs(m_212, 1e-12));
    REQUIRE_THAT(m[6], Catch::Matchers::WithinAbs(m_221, 1e-12));
    REQUIRE_THAT(m[7], Catch::Matchers::WithinAbs(m_222, 1e-12));   
}

TEST_CASE("Eringen Finite Deformation Relative Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    // Uniaxial extension with micro displacement gradient
    double delta = 0.1;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[8] = u[6] = u[4] = delta/2;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta/2.;

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    REQUIRE_THAT(Eps[0], Catch::Matchers::WithinAbs(delta*3./2. + std::pow(delta,2)/2., 1e-12));
    REQUIRE_THAT(Eps[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Eps[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Eps[3], Catch::Matchers::WithinAbs(0., 1e-12));

    // Simple shear with micro displacement gradient
    double gamma = 0.2;
    u = 0.;
    u[6] = u[3] = u[2] = gamma;
    u[8] = u[7] = u[5] = gamma/2.;

    phi = 0.;
    phi[7] = phi[6] = phi[5] = phi[4] = gamma/2.;

    CalcEringenFDRelativeStrain(u, phi, Eps);

    REQUIRE_THAT(Eps[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT(Eps[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(Eps[2], Catch::Matchers::WithinAbs(gamma, 1e-12));
    REQUIRE_THAT(Eps[3], Catch::Matchers::WithinAbs(std::pow(gamma,2)/2., 1e-12));
}

TEST_CASE("Eringen Finite Deformation Double Strain")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[8] = u[6] = u[4] = delta/2;
    u[15] = u[12] = u[11] = delta;
    u[17] = u[16] = u[14] = delta/2;

    // phi_xx and phi_yy linearly increase by amount dphi in x_1 and x_2 directions respectively
    double dphi = 0.1;
    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[0] = 0.;
    phi[2] = phi[1] = dphi;
    phi[15] = phi[14] = dphi;
    phi[13] = phi[12] = 0.;

    mfem::GridFunction Gamma(&dg_space);
    CalcEringenFDDoubleStrain(u, phi, Gamma);

    REQUIRE_THAT(Gamma[0], Catch::Matchers::WithinAbs(dphi*(1.+delta), 1e-12));
    REQUIRE_THAT(Gamma[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[3], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[4], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[5], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[6], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[7], Catch::Matchers::WithinAbs(dphi*(1.+delta), 1e-12));
}

TEST_CASE("Eringen Isotropic Finite Deformation Unsymmetric PK2 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    auto S_exact = mfem::DenseMatrix(2);
    S_exact = 0.;
    
    S_exact(0,0) += (lambda_c + tau_c) * (E[0] + E[3]);
    S_exact(0,0) += 2. * (mu_c + sigma_c) * E[0];
    S_exact(0,0) += eta_c * (Eps[0] + Eps[3]);
    S_exact(0,0) += (nu_c + kappa_c) * Eps[0];

    S_exact(0,1) += 2. * (mu_c + sigma_c ) * E[1];
    S_exact(0,1) += kappa_c * Eps[1] + nu_c * Eps[2];

    S_exact(1,0) += 2. * (mu_c + sigma_c ) * E[2];
    S_exact(1,0) += nu_c * Eps[1] + kappa_c * Eps[2];

    S_exact(1,1) += (lambda_c + tau_c) * (E[0] + E[3]);
    S_exact(1,1) += 2. * (mu_c + sigma_c) * E[3];
    S_exact(1,1) += eta_c * (Eps[0] + Eps[3]);
    S_exact(1,1) += (nu_c + kappa_c) * Eps[3];

    mfem::GridFunction S(&dg_space);
    CalcEringenFDUnsymPK2Stress(u, phi, MicroMat, S);

    REQUIRE_THAT(S[0], Catch::Matchers::WithinAbs(S_exact(0,0), 1e-12)); 
    REQUIRE_THAT(S[1], Catch::Matchers::WithinAbs(S_exact(0,1), 1e-12)); 
    REQUIRE_THAT(S[2], Catch::Matchers::WithinAbs(S_exact(1,0), 1e-12)); 
    REQUIRE_THAT(S[3], Catch::Matchers::WithinAbs(S_exact(1,1), 1e-12));
}

TEST_CASE("Eringen Isotropic Finite Deformation Symmetric PK2 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    auto Sigma_exact = mfem::DenseMatrix(2);
    Sigma_exact = 0.;
    
    Sigma_exact(0,0) += (lambda_c + 2.*tau_c) * (E[0] + E[3]);
    Sigma_exact(0,0) += 2. * (mu_c + 2.*sigma_c) * E[0];
    Sigma_exact(0,0) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma_exact(0,0) += (nu_c + kappa_c - sigma_c)*2.*Eps[0];

    Sigma_exact(0,1) += 2. * (mu_c + 2.*sigma_c) * E[1];
    Sigma_exact(0,1) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma_exact(1,0) += 2. * (mu_c + 2.*sigma_c) * E[2];
    Sigma_exact(1,0) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma_exact(1,1) += (lambda_c + 2.*tau_c) * (E[0] + E[3]);
    Sigma_exact(1,1) += 2. * (mu_c + 2.*sigma_c) * E[3];
    Sigma_exact(1,1) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma_exact(1,1) += (nu_c + kappa_c - sigma_c)*2.*Eps[3];

    mfem::GridFunction Sigma(&dg_space);
    CalcEringenFDSymPK2Stress(u, phi, MicroMat, Sigma);

    REQUIRE_THAT(Sigma[0], Catch::Matchers::WithinAbs(Sigma_exact(0,0), 1e-12)); 
    REQUIRE_THAT(Sigma[1], Catch::Matchers::WithinAbs(Sigma_exact(0,1), 1e-12)); 
    REQUIRE_THAT(Sigma[2], Catch::Matchers::WithinAbs(Sigma_exact(1,0), 1e-12)); 
    REQUIRE_THAT(Sigma[3], Catch::Matchers::WithinAbs(Sigma_exact(1,1), 1e-12));
}

TEST_CASE("Eringen Isotropic Finite Deformation Unsymmetric PK1 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    auto S = mfem::DenseMatrix(2);
    S = 0.;
    
    S(0,0) += (lambda_c + tau_c) * (E[0] + E[3]);
    S(0,0) += 2. * (mu_c + sigma_c) * E[0];
    S(0,0) += eta_c * (Eps[0] + Eps[3]);
    S(0,0) += (nu_c + kappa_c) * Eps[0];

    S(0,1) += 2. * (mu_c + sigma_c ) * E[1];
    S(0,1) += kappa_c * Eps[1] + nu_c * Eps[2];

    S(1,0) += 2. * (mu_c + sigma_c ) * E[2];
    S(1,0) += nu_c * Eps[1] + kappa_c * Eps[2];

    S(1,1) += (lambda_c + tau_c) * (E[0] + E[3]);
    S(1,1) += 2. * (mu_c + sigma_c) * E[3];
    S(1,1) += eta_c * (Eps[0] + Eps[3]);
    S(1,1) += (nu_c + kappa_c) * Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P_exact = mfem::DenseMatrix(2);
    mfem::MultABt(S, F, P_exact);

    mfem::GridFunction P(&dg_space);
    CalcEringenFDUnsymPK1Stress(u, phi, MicroMat, P);

    REQUIRE_THAT(P[0], Catch::Matchers::WithinAbs(P_exact(0,0), 1e-12)); 
    REQUIRE_THAT(P[1], Catch::Matchers::WithinAbs(P_exact(0,1), 1e-12)); 
    REQUIRE_THAT(P[2], Catch::Matchers::WithinAbs(P_exact(1,0), 1e-12)); 
    REQUIRE_THAT(P[3], Catch::Matchers::WithinAbs(P_exact(1,1), 1e-12));
}

TEST_CASE("Eringen Isotropic Finite Deformation Symmetric PK1 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    auto Sigma = mfem::DenseMatrix(2);
    Sigma = 0.;
    
    Sigma(0,0) += (lambda_c + 2.*tau_c) * (E[0] + E[3]);
    Sigma(0,0) += 2. * (mu_c + 2.*sigma_c) * E[0];
    Sigma(0,0) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(0,0) += (nu_c + kappa_c - sigma_c)*2.*Eps[0];

    Sigma(0,1) += 2. * (mu_c + 2.*sigma_c) * E[1];
    Sigma(0,1) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,0) += 2. * (mu_c + 2.*sigma_c) * E[2];
    Sigma(1,0) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,1) += (lambda_c + 2.*tau_c) * (E[0] + E[3]);
    Sigma(1,1) += 2. * (mu_c + 2.*sigma_c) * E[3];
    Sigma(1,1) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(1,1) += (nu_c + kappa_c - sigma_c)*2.*Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto Pi_exact = mfem::DenseMatrix(2);
    mfem::MultABt(Sigma, F, Pi_exact);

    mfem::GridFunction Pi(&dg_space);
    CalcEringenFDSymPK1Stress(u, phi, MicroMat, Pi);

    REQUIRE_THAT(Pi[0], Catch::Matchers::WithinAbs(Pi_exact(0,0), 1e-12)); 
    REQUIRE_THAT(Pi[1], Catch::Matchers::WithinAbs(Pi_exact(0,1), 1e-12)); 
    REQUIRE_THAT(Pi[2], Catch::Matchers::WithinAbs(Pi_exact(1,0), 1e-12)); 
    REQUIRE_THAT(Pi[3], Catch::Matchers::WithinAbs(Pi_exact(1,1), 1e-12));
}

TEST_CASE("Eringen Isotropic Finite Deformation Unsymmetric Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    auto S = mfem::DenseMatrix(2);
    S = 0.;
    
    S(0,0) += (lambda_c + tau_c) * (E[0] + E[3]);
    S(0,0) += 2. * (mu_c + sigma_c) * E[0];
    S(0,0) += eta_c * (Eps[0] + Eps[3]);
    S(0,0) += (nu_c + kappa_c) * Eps[0];

    S(0,1) += 2. * (mu_c + sigma_c ) * E[1];
    S(0,1) += kappa_c * Eps[1] + nu_c * Eps[2];

    S(1,0) += 2. * (mu_c + sigma_c ) * E[2];
    S(1,0) += nu_c * Eps[1] + kappa_c * Eps[2];

    S(1,1) += (lambda_c + tau_c) * (E[0] + E[3]);
    S(1,1) += 2. * (mu_c + sigma_c) * E[3];
    S(1,1) += eta_c * (Eps[0] + Eps[3]);
    S(1,1) += (nu_c + kappa_c) * Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P = mfem::DenseMatrix(2);
    mfem::MultABt(S, F, P);

    auto sigma_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, P, sigma_exact);

    sigma_exact *= (1./F.Det());

    mfem::GridFunction sigma(&dg_space);
    CalcEringenFDUnsymCauchyStress(u, phi, MicroMat, sigma);

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(sigma_exact(0,0), 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs(sigma_exact(0,1), 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs(sigma_exact(1,0), 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs(sigma_exact(1,1), 1e-12));
}

TEST_CASE("Eringen Isotropic Finite Deformation Symmetric Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

        auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    auto Sigma = mfem::DenseMatrix(2);
    Sigma = 0.;
    
    Sigma(0,0) += (lambda_c + 2.*tau_c) * (E[0] + E[3]);
    Sigma(0,0) += 2. * (mu_c + 2.*sigma_c) * E[0];
    Sigma(0,0) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(0,0) += (nu_c + kappa_c - sigma_c)*2.*Eps[0];

    Sigma(0,1) += 2. * (mu_c + 2.*sigma_c) * E[1];
    Sigma(0,1) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,0) += 2. * (mu_c + 2.*sigma_c) * E[2];
    Sigma(1,0) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,1) += (lambda_c + 2.*tau_c) * (E[0] + E[3]);
    Sigma(1,1) += 2. * (mu_c + 2.*sigma_c) * E[3];
    Sigma(1,1) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(1,1) += (nu_c + kappa_c - sigma_c)*2.*Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto Pi = mfem::DenseMatrix(2);
    mfem::MultABt(Sigma, F, Pi);

    auto s_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, Pi, s_exact);

    s_exact *= (1./F.Det());

    mfem::GridFunction s(&dg_space);
    CalcEringenFDSymCauchyStress(u, phi, MicroMat, s);

    REQUIRE_THAT(s[0], Catch::Matchers::WithinAbs(s_exact(0,0), 1e-12)); 
    REQUIRE_THAT(s[1], Catch::Matchers::WithinAbs(s_exact(0,1), 1e-12)); 
    REQUIRE_THAT(s[2], Catch::Matchers::WithinAbs(s_exact(1,0), 1e-12)); 
    REQUIRE_THAT(s[3], Catch::Matchers::WithinAbs(s_exact(1,1), 1e-12));
}

TEST_CASE("Eringen Isotropic Finite Deformation Double Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    double tau1_c = tau1.constant;
    double tau2_c = tau2.constant;
    double tau3_c = tau3.constant;
    double tau4_c = tau4.constant;
    double tau5_c = tau5.constant;
    double tau6_c = tau6.constant;
    double tau7_c = tau7.constant;
    double tau8_c = tau8.constant;
    double tau9_c = tau9.constant;
    double tau10_c = tau10.constant;
    double tau11_c = tau11.constant;

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[8] = u[6] = u[4] = delta/2;
    u[15] = u[12] = u[11] = delta;
    u[17] = u[16] = u[14] = delta/2;

    // phi_xx and phi_yy linearly increase by amount dphi in x_1 and x_2 directions respectively
    double dphi = 0.1;
    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[0] = 0.;
    phi[2] = phi[1] = dphi;
    phi[15] = phi[14] = dphi;
    phi[13] = phi[12] = 0.;

    mfem::GridFunction m(&dg_space);
    CalcEringenFDDoubleStress(u, phi, MicroMat, m);

    // Note that the average chi mapping is dphi/2. and index ordering kij
    double m_111 = (2.*tau1_c + 2.*tau2_c + tau3_c + tau4_c + 2.*tau5_c + tau6_c + tau7_c 
                    + 2.*tau8_c + tau9_c + tau10_c + tau11_c)*dphi*(1.+delta)*(1.+dphi/2.);
    double m_112 = (tau2_c + tau5_c + tau6_c)*dphi*(1.+delta)*(1.+dphi/2.);
    double m_121 = (tau1_c + tau4_c + tau5_c)*dphi*(1.+delta)*(1.+dphi/2.);
    double m_122 = (tau1_c + tau2_c + tau3_c)*dphi*(1.+delta)*(1.+dphi/2.);
    double m_211 = (tau1_c + tau2_c + tau3_c)*dphi*(1.+delta)*(1.+dphi/2.);
    double m_212 = (tau1_c + tau4_c + tau5_c)*dphi*(1.+delta)*(1.+dphi/2.);
    double m_221 = (tau2_c + tau5_c + tau6_c)*dphi*(1.+delta)*(1.+dphi/2.);
    double m_222 = (2.*tau1_c + 2.*tau2_c + tau3_c + tau4_c + 2.*tau5_c + tau6_c + tau7_c 
                    + 2.*tau8_c + tau9_c + tau10_c + tau11_c)*dphi*(1.+delta)*(1.+dphi/2.);

    REQUIRE_THAT(m[0], Catch::Matchers::WithinAbs(m_111, 1e-12));
    REQUIRE_THAT(m[1], Catch::Matchers::WithinAbs(m_112, 1e-12));
    REQUIRE_THAT(m[2], Catch::Matchers::WithinAbs(m_121, 1e-12));
    REQUIRE_THAT(m[3], Catch::Matchers::WithinAbs(m_122, 1e-12));
    REQUIRE_THAT(m[4], Catch::Matchers::WithinAbs(m_211, 1e-12));
    REQUIRE_THAT(m[5], Catch::Matchers::WithinAbs(m_212, 1e-12));
    REQUIRE_THAT(m[6], Catch::Matchers::WithinAbs(m_221, 1e-12));
    REQUIRE_THAT(m[7], Catch::Matchers::WithinAbs(m_222, 1e-12));   
}

TEST_CASE("Isotropic Micromorphic Finite Deformation Helmholtz 2-D Free Energy")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space_2 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);
    auto dg_space_3 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    IsotropicMicromorphicMaterial MicroMat;
    MicroMat.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    // Displacement and micro displacement gradient fields are intentionally symmetric about the 
    // center point of the element such that the approxmation matches

    double delta = 0.1;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[7] = u[3] = u[0] = -delta;
    u[15] = u[12] = u[11] = delta;
    u[13] = u[10] = u[9] = -delta;

    double dphi = 0.01;
    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[0] = dphi;
    phi[2] = phi[1] = -dphi;
    phi[15] = phi[14] = -dphi;
    phi[13] = phi[12] = dphi;

    mfem::GridFunction E_gf(&dg_space_2);
    CalcGreenLagrangeStrain(u, E_gf);

    mfem::GridFunction Eps_gf(&dg_space_2);
    CalcEringenFDRelativeStrain(u, phi, Eps_gf);

    mfem::GridFunction Gamma_gf(&dg_space_3);
    CalcEringenFDDoubleStrain(u, phi, Gamma_gf);

    mfem::DenseMatrix E(dim), Eps(dim);
    mfem::DenseTensor Gamma(dim, dim, dim);

    for (int i=0; i<dim; i++)
    {
        for (int j=0; j<dim; j++)
        {
            E(i,j) = E_gf[dim*i+j];
            Eps(i,j) = Eps_gf[dim*i+j];
            
            for (int k=0; k<dim; k++)
            {
                Gamma(i,j,k) = Gamma_gf[dim*dim*i+dim*j+k];
            }
        }
    }

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;
    double tau1_c = tau1.constant;
    double tau2_c = tau2.constant;
    double tau3_c = tau3.constant;
    double tau4_c = tau4.constant;
    double tau5_c = tau5.constant;
    double tau6_c = tau6.constant;
    double tau7_c = tau7.constant;
    double tau8_c = tau8.constant;
    double tau9_c = tau9.constant;
    double tau10_c = tau10.constant;
    double tau11_c = tau11.constant;

    double E_trace = 0., E_contraction = 0.;
    double Eps_trace = 0., Eps_contraction = 0., Eps_contraction_T = 0.;
    double E_Eps_contraction = 0., E_Eps_contraction_T = 0.;
    double term1a = 0., term1b = 0., term2a = 0., term2b = 0., term3  = 0.;
    double term4  = 0., term5a = 0., term5b = 0., term6  = 0., term7  = 0.;
    double term8a = 0., term8b = 0., term9  = 0., term10 = 0., term11 = 0.;
    mfem::Vector Gamma_jji(dim), Gamma_ijj(dim), Gamma_jij(dim);
    Gamma_jji = 0., Gamma_ijj = 0., Gamma_jij = 0.;

    for (int k=0; k<dim; k++)
    {
        E_trace += E(k,k);
        Eps_trace += Eps(k,k);

        for (int l=0; l<dim; l++)
        {
            E_contraction += E(k,l) * E(k,l);
            Eps_contraction += Eps(k,l) * Eps(k,l);
            Eps_contraction_T += Eps(k,l) * Eps(l,k);
            E_Eps_contraction  += E(k,l) * Eps(k,l);
            E_Eps_contraction_T += E(k,l) * Eps(l,k);

            Gamma_jji[k] += Gamma(l,l,k);
            Gamma_ijj[k] += Gamma(k,l,l);
            Gamma_jij[k] += Gamma(l,k,l);
        
            for (int m=0; m<dim; m++)
            {
                term7  += Gamma(k,l,m)*Gamma(k,l,m);
                term8a += Gamma(k,l,m)*Gamma(m,k,l);
                term8b += Gamma(k,l,m)*Gamma(l,m,k);
                term9  += Gamma(k,l,m)*Gamma(k,m,l);
                term10 += Gamma(k,l,m)*Gamma(l,k,m);
                term11 += Gamma(k,l,m)*Gamma(m,l,k);
            }
        }

        term1a += Gamma_jji[k] * Gamma_ijj[k];
        term1b += Gamma_ijj[k] * Gamma_jji[k];
        term2a += Gamma_jji[k] * Gamma_jij[k];
        term2b += Gamma_jji[k] * Gamma_jji[k];
        term3  += Gamma_jji[k] * Gamma_jji[k];
        term4  += Gamma_ijj[k] * Gamma_ijj[k];
        term5a += Gamma_jji[k] * Gamma_ijj[k];
        term5b += Gamma_ijj[k] * Gamma_jij[k];
        term6  += Gamma_jji[k] * Gamma_jij[k];
    }

    double exact_free_energy = lambda_c * E_trace * E_trace / 2.;
    exact_free_energy += mu_c * E_contraction;
    exact_free_energy += (eta_c - tau_c) * Eps_trace * Eps_trace / 2.;
    exact_free_energy += (kappa_c - sigma_c) * Eps_contraction / 2.;
    exact_free_energy += (nu_c - sigma_c) * Eps_contraction_T / 2.;
    exact_free_energy += (tau1_c*(term1a + term1b) + tau2_c*(term2a + term2b)) / 2.;
    exact_free_energy += (tau3_c*term3 + tau4_c*term4 + tau5_c*(term5a + term5b)) / 2.;
    exact_free_energy += (tau6_c*term6 + tau7_c*term7 + tau8_c*(term8a + term8b)) / 2.;
    exact_free_energy += (tau9_c*term9 + tau10_c*term10 + tau11_c*term11) / 2.;
    exact_free_energy += tau_c * E_trace * Eps_trace;
    exact_free_energy += sigma_c * (E_Eps_contraction + E_Eps_contraction_T);

    double free_energy = GetFDIsotropicMicromorphicHelmholtzEnergy(u, phi, MicroMat);
    REQUIRE_THAT(free_energy, Catch::Matchers::WithinAbs(exact_free_energy, 1e-2));
}

TEST_CASE("Fung Micromorphic Finite Deformation Unsymmetric PK2 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto S_exact = mfem::DenseMatrix(2);
    S_exact = 0.;
    
    S_exact(0,0) += a_c * (A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1]) * std::exp(Lambda);
    S_exact(0,0) += tau_c * (E[0] + E[3]);
    S_exact(0,0) += 2. * sigma_c * E[0];
    S_exact(0,0) += eta_c * (Eps[0] + Eps[3]);
    S_exact(0,0) += (nu_c + kappa_c) * Eps[0];

    S_exact(0,1) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S_exact(0,1) += 2. * sigma_c * E[1];
    S_exact(0,1) += kappa_c * Eps[1] + nu_c * Eps[2];

    S_exact(1,0) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S_exact(1,0) += 2. * sigma_c * E[2];
    S_exact(1,0) += nu_c * Eps[1] + kappa_c * Eps[2];

    S_exact(1,1) += a_c * (A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1]) * std::exp(Lambda);
    S_exact(1,1) += tau_c * (E[0] + E[3]);
    S_exact(1,1) += 2. * sigma_c * E[3];
    S_exact(1,1) += eta_c * (Eps[0] + Eps[3]);
    S_exact(1,1) += (nu_c + kappa_c) * Eps[3];

    mfem::GridFunction S(&dg_space);
    CalcFungEringenFDUnsymPK2Stress<2>(u, phi, MicroMat, S);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((S[0]-S_exact(0,0))/S[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[1]-S_exact(0,1))/S[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[2]-S_exact(1,0))/S[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[3]-S_exact(1,1))/S[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Fung Micromorphic Finite Deformation Symmetric PK2 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto Sigma_exact = mfem::DenseMatrix(2);
    Sigma_exact = 0.;
    
    Sigma_exact(0,0) += a_c*(A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1])*std::exp(Lambda);
    Sigma_exact(0,0) += 2. * tau_c * (E[0] + E[3]);
    Sigma_exact(0,0) += 4. * sigma_c * E[0];
    Sigma_exact(0,0) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma_exact(0,0) += (nu_c + kappa_c - sigma_c)*2.*Eps[0];

    Sigma_exact(0,1) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma_exact(0,1) += 4. * sigma_c * E[1];
    Sigma_exact(0,1) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma_exact(1,0) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma_exact(1,0) += 4. * sigma_c * E[2];
    Sigma_exact(1,0) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma_exact(1,1) += a_c*(A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1])*std::exp(Lambda);
    Sigma_exact(1,1) += 2. * tau_c * (E[0] + E[3]);
    Sigma_exact(1,1) += 4. * sigma_c * E[3];
    Sigma_exact(1,1) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma_exact(1,1) += (nu_c + kappa_c - sigma_c)*2.*Eps[3];

    mfem::GridFunction Sigma(&dg_space);
    CalcFungEringenFDSymPK2Stress<2>(u, phi, MicroMat, Sigma);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((Sigma[0]-Sigma_exact(0,0))/Sigma[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[1]-Sigma_exact(0,1))/Sigma[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[2]-Sigma_exact(1,0))/Sigma[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[3]-Sigma_exact(1,1))/Sigma[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Fung Micromorphic Finite Deformation Unsymmetric PK1 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto S = mfem::DenseMatrix(2);
    S = 0.;
    
    S(0,0) += a_c * (A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1]) * std::exp(Lambda);
    S(0,0) += tau_c * (E[0] + E[3]);
    S(0,0) += 2. * sigma_c * E[0];
    S(0,0) += eta_c * (Eps[0] + Eps[3]);
    S(0,0) += (nu_c + kappa_c) * Eps[0];

    S(0,1) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(0,1) += 2. * sigma_c * E[1];
    S(0,1) += kappa_c * Eps[1] + nu_c * Eps[2];

    S(1,0) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(1,0) += 2. * sigma_c * E[2];
    S(1,0) += nu_c * Eps[1] + kappa_c * Eps[2];

    S(1,1) += a_c * (A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1]) * std::exp(Lambda);
    S(1,1) += tau_c * (E[0] + E[3]);
    S(1,1) += 2. * sigma_c * E[3];
    S(1,1) += eta_c * (Eps[0] + Eps[3]);
    S(1,1) += (nu_c + kappa_c) * Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P_exact = mfem::DenseMatrix(2);
    mfem::MultABt(S, F, P_exact);

    mfem::GridFunction P(&dg_space);
    CalcFungEringenFDUnsymPK1Stress<2>(u, phi, MicroMat, P);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((P[0]-P_exact(0,0))/P[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[1]-P_exact(0,1))/P[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[2]-P_exact(1,0))/P[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[3]-P_exact(1,1))/P[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Fung Micromorphic Finite Deformation Symmetric PK1 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto Sigma = mfem::DenseMatrix(2);
    Sigma = 0.;
    
    Sigma(0,0) += a_c*(A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1])*std::exp(Lambda);
    Sigma(0,0) += 2. * tau_c * (E[0] + E[3]);
    Sigma(0,0) += 4. * sigma_c * E[0];
    Sigma(0,0) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(0,0) += (nu_c + kappa_c - sigma_c)*2.*Eps[0];

    Sigma(0,1) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma(0,1) += 4. * sigma_c * E[1];
    Sigma(0,1) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,0) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma(1,0) += 4. * sigma_c * E[2];
    Sigma(1,0) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,1) += a_c*(A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1])*std::exp(Lambda);
    Sigma(1,1) += 2. * tau_c * (E[0] + E[3]);
    Sigma(1,1) += 4. * sigma_c * E[3];
    Sigma(1,1) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(1,1) += (nu_c + kappa_c - sigma_c)*2.*Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto Pi_exact = mfem::DenseMatrix(2);
    mfem::MultABt(Sigma, F, Pi_exact);

    mfem::GridFunction Pi(&dg_space);
    CalcFungEringenFDSymPK1Stress<2>(u, phi, MicroMat, Pi);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((Pi[0]-Pi_exact(0,0))/Pi[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[1]-Pi_exact(0,1))/Pi[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[2]-Pi_exact(1,0))/Pi[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[3]-Pi_exact(1,1))/Pi[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Fung Eringen Micromorphic Finite Deformation Unsymmetric Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);
    
    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto S = mfem::DenseMatrix(2);
    S = 0.;
    
    S(0,0) += a_c * (A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1]) * std::exp(Lambda);
    S(0,0) += tau_c * (E[0] + E[3]);
    S(0,0) += 2. * sigma_c * E[0];
    S(0,0) += eta_c * (Eps[0] + Eps[3]);
    S(0,0) += (nu_c + kappa_c) * Eps[0];

    S(0,1) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(0,1) += 2. * sigma_c * E[1];
    S(0,1) += kappa_c * Eps[1] + nu_c * Eps[2];

    S(1,0) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(1,0) += 2. * sigma_c * E[2];
    S(1,0) += nu_c * Eps[1] + kappa_c * Eps[2];

    S(1,1) += a_c * (A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1]) * std::exp(Lambda);
    S(1,1) += tau_c * (E[0] + E[3]);
    S(1,1) += 2. * sigma_c * E[3];
    S(1,1) += eta_c * (Eps[0] + Eps[3]);
    S(1,1) += (nu_c + kappa_c) * Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P = mfem::DenseMatrix(2);
    mfem::MultABt(S, F, P);

    auto sigma_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, P, sigma_exact);

    sigma_exact *= (1./F.Det());

    mfem::GridFunction sigma(&dg_space);
    CalcFungEringenFDUnsymCauchyStress<2>(u, phi, MicroMat, sigma);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((sigma[0]-sigma_exact(0,0))/sigma[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[1]-sigma_exact(0,1))/sigma[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[2]-sigma_exact(1,0))/sigma[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[3]-sigma_exact(1,1))/sigma[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Fung Eringen Micromorphic Finite Deformation Symmetric Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[2] = phi[1] = phi[0] = delta;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto Sigma = mfem::DenseMatrix(2);
    Sigma = 0.;
    
    Sigma(0,0) += a_c*(A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1])*std::exp(Lambda);
    Sigma(0,0) += 2. * tau_c * (E[0] + E[3]);
    Sigma(0,0) += 4. * sigma_c * E[0];
    Sigma(0,0) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(0,0) += (nu_c + kappa_c - sigma_c)*2.*Eps[0];

    Sigma(0,1) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma(0,1) += 4. * sigma_c * E[1];
    Sigma(0,1) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,0) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma(1,0) += 4. * sigma_c * E[2];
    Sigma(1,0) += (nu_c + kappa_c - sigma_c)*(Eps[1] + Eps[2]);

    Sigma(1,1) += a_c*(A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1])*std::exp(Lambda);
    Sigma(1,1) += 2. * tau_c * (E[0] + E[3]);
    Sigma(1,1) += 4. * sigma_c * E[3];
    Sigma(1,1) += (2.*eta_c - tau_c) * (Eps[0] + Eps[3]);
    Sigma(1,1) += (nu_c + kappa_c - sigma_c)*2.*Eps[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto Pi = mfem::DenseMatrix(2);
    mfem::MultABt(Sigma, F, Pi);

    auto s_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, Pi, s_exact);

    s_exact *= (1./F.Det());

    mfem::GridFunction s(&dg_space);
    CalcFungEringenFDSymCauchyStress<2>(u, phi, MicroMat, s);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((s[0]-s_exact(0,0))/s[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[1]-s_exact(0,1))/s[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[2]-s_exact(1,0))/s[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[3]-s_exact(1,1))/s[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Fung Micromorphic Finite Deformation Helmholtz 2-D Free Energy")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space_2 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);
    auto dg_space_3 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim*dim);

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    MicroMat.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    // Displacement and micro displacement gradient fields are intentionally symmetric about the 
    // center point of the element such that the approxmation matches

    double delta = 0.1;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[7] = u[3] = u[0] = -delta;
    u[15] = u[12] = u[11] = delta;
    u[13] = u[10] = u[9] = -delta;

    double dphi = 0.01;
    mfem::GridFunction phi(&phi_space);
    phi = 0.;
    phi[3] = phi[0] = dphi;
    phi[2] = phi[1] = -dphi;
    phi[15] = phi[14] = -dphi;
    phi[13] = phi[12] = dphi;

    mfem::GridFunction E_gf(&dg_space_2);
    CalcGreenLagrangeStrain(u, E_gf);

    mfem::GridFunction Eps_gf(&dg_space_2);
    CalcEringenFDRelativeStrain(u, phi, Eps_gf);

    mfem::GridFunction Gamma_gf(&dg_space_3);
    CalcEringenFDDoubleStrain(u, phi, Gamma_gf);

    mfem::DenseMatrix E(dim), Eps(dim);
    mfem::DenseTensor Gamma(dim, dim, dim);

    for (int i=0; i<dim; i++)
    {
        for (int j=0; j<dim; j++)
        {
            E(i,j) = E_gf[dim*i+j];
            Eps(i,j) = Eps_gf[dim*i+j];
            
            for (int k=0; k<dim; k++)
            {
                Gamma(i,j,k) = Gamma_gf[dim*dim*i+dim*j+k];
            }
        }
    }
    
    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;
    double tau1_c = tau1.constant;
    double tau2_c = tau2.constant;
    double tau3_c = tau3.constant;
    double tau4_c = tau4.constant;
    double tau5_c = tau5.constant;
    double tau6_c = tau6.constant;
    double tau7_c = tau7.constant;
    double tau8_c = tau8.constant;
    double tau9_c = tau9.constant;
    double tau10_c = tau10.constant;
    double tau11_c = tau11.constant;

    double E_trace = 0., E_contraction = 0.;
    double Eps_trace = 0., Eps_contraction = 0., Eps_contraction_T = 0.;
    double E_Eps_contraction = 0., E_Eps_contraction_T = 0.;
    double term1a = 0., term1b = 0., term2a = 0., term2b = 0., term3  = 0.;
    double term4  = 0., term5a = 0., term5b = 0., term6  = 0., term7  = 0.;
    double term8a = 0., term8b = 0., term9  = 0., term10 = 0., term11 = 0.;
    mfem::Vector Gamma_jji(dim), Gamma_ijj(dim), Gamma_jij(dim);
    Gamma_jji = 0., Gamma_ijj = 0., Gamma_jij = 0.;

    for (int k=0; k<dim; k++)
    {
        E_trace += E(k,k);
        Eps_trace += Eps(k,k);

        for (int l=0; l<dim; l++)
        {
            Eps_contraction += Eps(k,l) * Eps(k,l);
            Eps_contraction_T += Eps(k,l) * Eps(l,k);
            E_Eps_contraction  += E(k,l) * Eps(k,l);
            E_Eps_contraction_T += E(k,l) * Eps(l,k);

            Gamma_jji[k] += Gamma(l,l,k);
            Gamma_ijj[k] += Gamma(k,l,l);
            Gamma_jij[k] += Gamma(l,k,l);
        
            for (int m=0; m<dim; m++)
            {
                term7  += Gamma(k,l,m)*Gamma(k,l,m);
                term8a += Gamma(k,l,m)*Gamma(m,k,l);
                term8b += Gamma(k,l,m)*Gamma(l,m,k);
                term9  += Gamma(k,l,m)*Gamma(k,m,l);
                term10 += Gamma(k,l,m)*Gamma(l,k,m);
                term11 += Gamma(k,l,m)*Gamma(m,l,k);
            }
        }

        term1a += Gamma_jji[k] * Gamma_ijj[k];
        term1b += Gamma_ijj[k] * Gamma_jji[k];
        term2a += Gamma_jji[k] * Gamma_jij[k];
        term2b += Gamma_jji[k] * Gamma_jji[k];
        term3  += Gamma_jji[k] * Gamma_jji[k];
        term4  += Gamma_ijj[k] * Gamma_ijj[k];
        term5a += Gamma_jji[k] * Gamma_ijj[k];
        term5b += Gamma_ijj[k] * Gamma_jij[k];
        term6  += Gamma_jji[k] * Gamma_jij[k];
    }

    double Lambda = A1f_c*std::pow(E(0,0), 2);
    Lambda += A2f_c*std::pow(E(1,1), 2);
    Lambda += 2.*A3f_c*E(0,0)*E(1,1);
    Lambda += A4f_c*std::pow(E(0,1), 2);
    Lambda += 2.*A5f_c*E(0,1)*E(0,0);
    Lambda += 2.*A6f_c*E(0,1)*E(1,1);

    double free_energy = (a_c/2.) * (std::exp(Lambda) - 1.);
    free_energy += (eta_c - tau_c) * Eps_trace * Eps_trace / 2.;
    free_energy += (kappa_c - sigma_c) * Eps_contraction / 2.;
    free_energy += (nu_c - sigma_c) * Eps_contraction_T / 2.;
    free_energy += (tau1_c*(term1a + term1b) + tau2_c*(term2a + term2b)) / 2.;
    free_energy += (tau3_c*term3 + tau4_c*term4 + tau5_c*(term5a + term5b)) / 2.;
    free_energy += (tau6_c*term6 + tau7_c*term7 + tau8_c*(term8a + term8b)) / 2.;
    free_energy += (tau9_c*term9 + tau10_c*term10 + tau11_c*term11) / 2.;
    free_energy += tau_c * E_trace * Eps_trace;
    free_energy += sigma_c * (E_Eps_contraction + E_Eps_contraction_T);

    double computed_free_energy = GetFDFungMicromorphicHelmholtzEnergy<2>(u, phi, MicroMat);
    REQUIRE_THAT(computed_free_energy, Catch::Matchers::WithinAbs(free_energy, 1e-2));
}
