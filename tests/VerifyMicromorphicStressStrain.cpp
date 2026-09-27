#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "micromorphic.hpp"
#include "MethodOfManufacturedSolutions.hpp"
#include "TestParameters.hpp"
#include <string>
#include <fstream>
#define _USE_MATH_DEFINES
#include <cmath>

TEST_CASE("Displacement Gradient (micromorphic)")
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
    CalcDisplacementGradient(u, disp_grad);

    REQUIRE_THAT(disp_grad[0], Catch::Matchers::WithinAbs((lambda*cos_theta-1.), 1e-12));
    REQUIRE_THAT(disp_grad[1], Catch::Matchers::WithinAbs((-sin_theta), 1e-12));
    REQUIRE_THAT(disp_grad[2], Catch::Matchers::WithinAbs((lambda*sin_theta), 1e-12));
    REQUIRE_THAT(disp_grad[3], Catch::Matchers::WithinAbs((cos_theta-1.), 1e-12));
}

TEST_CASE("Linear Strain (micromorphic)")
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
    CalcLinearStrain(u, eps);

    REQUIRE_THAT(eps[0], Catch::Matchers::WithinAbs(delta, 1e-12));
    REQUIRE_THAT(eps[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[3], Catch::Matchers::WithinAbs(0., 1e-12));

    // Simple shear
    double gamma = 0.02;
    u = 0.;
    u[3] = u[2] = gamma;

    CalcLinearStrain(u, eps);
    
    REQUIRE_THAT(eps[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT(eps[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(eps[2], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(eps[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Green-Lagrange Strain (micromorphic)")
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

TEST_CASE("Von Mises Equivalent Stress (micromorphic)")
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

    mfem::GridFunction VMStress(&dg_scalar_space);
    CalcVonMisesStress(sigma, VMStress);

    double tmp = std::pow((sigma[0] - (sigma[0] + sigma[3])/dim), 2);
    tmp += std::pow(sigma[1], 2);
    tmp += std::pow(sigma[2], 2);
    tmp += std::pow((sigma[3] - (sigma[0] + sigma[3])/dim), 2);

    REQUIRE_THAT(VMStress[0], Catch::Matchers::WithinAbs(std::sqrt(3./2.*tmp), 1e-12));
}

TEST_CASE("Micromorphic Linear Relative Strain")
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
    CalcMicromorphicLinearRelativeStrain<LinearFormulation::Mindlin>(u, phi, e);

    REQUIRE_THAT(e[0], Catch::Matchers::WithinAbs(delta/2., 1e-12));
    REQUIRE_THAT(e[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[3], Catch::Matchers::WithinAbs(0., 1e-12));

    mfem::GridFunction eps(&dg_space);
    CalcMicromorphicLinearRelativeStrain<LinearFormulation::Eringen>(u, phi, eps);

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

    CalcMicromorphicLinearRelativeStrain<LinearFormulation::Mindlin>(u, phi, e);

    REQUIRE_THAT(e[0], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(e[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(e[3], Catch::Matchers::WithinAbs(0., 1e-12));

    CalcMicromorphicLinearRelativeStrain<LinearFormulation::Eringen>(u, phi, eps);

    REQUIRE_THAT(eps[0], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(eps[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(eps[2], Catch::Matchers::WithinAbs(gamma, 1e-12));
    REQUIRE_THAT(eps[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Micromorphic Linear Double Strain")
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
    CalcMicromorphicLinearDoubleStrain(phi, K);

    REQUIRE_THAT(K[0], Catch::Matchers::WithinAbs(dphi, 1e-12));
    REQUIRE_THAT(K[1], Catch::Matchers::WithinAbs(0, 1e-12));
    REQUIRE_THAT(K[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[3], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[4], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[5], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[6], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(K[7], Catch::Matchers::WithinAbs(dphi, 1e-12));
}

TEST_CASE("Micromorphic Linear Symmetric Cauchy Stress")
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

    MicromorphicIsotropicMaterial Mindlin_material;
    Mindlin_material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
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

    mfem::GridFunction sigma_(&dg_space);
    CalcMicromorphicLinearSymStress<LinearFormulation::Mindlin>(eps, e, Mindlin_material, sigma_);

    REQUIRE_THAT(sigma_[0], Catch::Matchers::WithinAbs(((2.*mu_c+lambda_c)*delta + (2.*g2_c+g1_c)*delta/2.), 1e-12)); 
    REQUIRE_THAT(sigma_[1], Catch::Matchers::WithinAbs((mu_c*gamma + g2_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(sigma_[2], Catch::Matchers::WithinAbs((mu_c*gamma + g2_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(sigma_[3], Catch::Matchers::WithinAbs((lambda_c*delta + g1_c*delta/2.), 1e-12));

    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    MicromorphicIsotropicMaterial Eringen_material;
    Eringen_material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                        tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    mfem::GridFunction s(&dg_space);
    CalcMicromorphicLinearSymStress<LinearFormulation::Eringen>(eps, e, Eringen_material, s); // Strains reversed

    double s_11 = (2.*(mu_c+2.*sigma_c)+(lambda_c+2.*tau_c))*delta + (2.*(kappa_c+nu_c-sigma_c)+2.*eta_c-tau_c)*delta/2.;
    double s_12 = (mu_c+2.*sigma_c)*gamma + (kappa_c+nu_c-sigma_c)*gamma/2.;
    double s_21 = (mu_c+2.*sigma_c)*gamma + (kappa_c+nu_c-sigma_c)*gamma/2.;
    double s_22 = (lambda_c+2.*tau_c)*delta + (2.*eta_c-tau_c)*delta/2.;

    REQUIRE_THAT(s[0], Catch::Matchers::WithinAbs(s_11, 1e-12)); 
    REQUIRE_THAT(s[1], Catch::Matchers::WithinAbs(s_12, 1e-12)); 
    REQUIRE_THAT(s[2], Catch::Matchers::WithinAbs(s_21, 1e-12)); 
    REQUIRE_THAT(s[3], Catch::Matchers::WithinAbs(s_22, 1e-12));
}

TEST_CASE("Micromorphic Linear Unsymmetric Stress")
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

    MicromorphicIsotropicMaterial Mindlin_material;
    Mindlin_material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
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
    CalcMicromorphicLinearUnsymStress<LinearFormulation::Mindlin>(eps, e, Mindlin_material, s);

    REQUIRE_THAT(s[0], Catch::Matchers::WithinAbs(((g1_c+2.*g2_c)*delta + (b1_c+b2_c+b3_c)*delta/2.), 1e-12)); 
    REQUIRE_THAT(s[1], Catch::Matchers::WithinAbs((g2_c*gamma + b2_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(s[2], Catch::Matchers::WithinAbs((g2_c*gamma + b3_c*gamma/2.), 1e-12)); 
    REQUIRE_THAT(s[3], Catch::Matchers::WithinAbs((g1_c*delta + b1_c*delta/2.), 1e-12));

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double eta_c = eta.constant;
    double nu_c = nu.constant;
    double kappa_c = kappa.constant;
    double tau_c = tau.constant;
    double sigma_c = sigma.constant;

    MicromorphicIsotropicMaterial Eringen_material;
    Eringen_material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    mfem::GridFunction sigma(&dg_space);
    CalcMicromorphicLinearUnsymStress<LinearFormulation::Eringen>(eps, e, Eringen_material, sigma);

    double sigma_11 = (2.*(mu_c+sigma_c)+(lambda_c+tau_c))*delta + (kappa_c+nu_c+eta_c)*delta/2.;
    double sigma_12 = (mu_c+sigma_c)*gamma + kappa_c*gamma/2.;
    double sigma_21 = (mu_c+sigma_c)*gamma + nu_c*gamma/2.;
    double sigma_22 = (lambda_c+tau_c)*delta + eta_c*delta/2.;

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(sigma_11, 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs(sigma_12, 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs(sigma_21, 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs(sigma_22, 1e-12));
}
TEST_CASE("Micromorphic Linear Double Stress")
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

    MicromorphicIsotropicMaterial Mindlin_material;
    Mindlin_material.SetMindlinProps(lambda, mu, b1, b2, b3, g1, g2, A1, A2, A3,
                                    A4, A5, A8, A10, A11, A13, A14, A15);
    double dphi= 0.02;
    mfem::GridFunction K(&dg_space);
    K = 0.;
    K[7] = K[0] = dphi;

    mfem::GridFunction S(&dg_space);
    CalcMicromorphicLinearDoubleStress<LinearFormulation::Mindlin>(K, Mindlin_material, S);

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

    MicromorphicIsotropicMaterial Eringen_material;
    Eringen_material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    mfem::GridFunction m(&dg_space);
    CalcMicromorphicLinearDoubleStress<LinearFormulation::Eringen>(K, Eringen_material, m);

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
TEST_CASE("Micromorphic Nonlinear Relative Strain")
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
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps); 

    REQUIRE_THAT(Eps[0], Catch::Matchers::WithinAbs(delta*3./2. + std::pow(delta,2)/2., 1e-12));
    REQUIRE_THAT(Eps[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Eps[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Eps[3], Catch::Matchers::WithinAbs(0., 1e-12));

    Eps = 0.;
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps); 

    REQUIRE_THAT(Eps[0], Catch::Matchers::WithinAbs(delta*(delta+1.)/2., 1e-12));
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

    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps);

    REQUIRE_THAT(Eps[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT(Eps[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(Eps[2], Catch::Matchers::WithinAbs(gamma, 1e-12));
    REQUIRE_THAT(Eps[3], Catch::Matchers::WithinAbs(std::pow(gamma,2)/2., 1e-12));

    Eps = 0.;
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps);

    REQUIRE_THAT(Eps[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT(Eps[1], Catch::Matchers::WithinAbs(gamma/2., 1e-12));
    REQUIRE_THAT(Eps[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Eps[3], Catch::Matchers::WithinAbs(std::pow(gamma,2)/2., 1e-12));
}

TEST_CASE("Micromorphic Nonlinear Double Strain")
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
    CalcMicromorphicNonlinearDoubleStrain(u, phi, Gamma);

    REQUIRE_THAT(Gamma[0], Catch::Matchers::WithinAbs(dphi*(1.+delta), 1e-12));
    REQUIRE_THAT(Gamma[1], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[2], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[3], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[4], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[5], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[6], Catch::Matchers::WithinAbs(0., 1e-12));
    REQUIRE_THAT(Gamma[7], Catch::Matchers::WithinAbs(dphi*(1.+delta), 1e-12));
}

TEST_CASE("Micromorphic Isotropic Finite Deformation Unsymmetric Stress")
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

    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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

    // The first set of tests here is are for Eringen's formulation
    mfem::GridFunction Eps(&dg_space);
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps);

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
    CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2>(u, phi, material, S);

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P_exact = mfem::DenseMatrix(2);
    mfem::MultABt(S_exact, F, P_exact);

    mfem::GridFunction P(&dg_space);
    CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1>(u, phi, material, P);

    auto sigma_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, P_exact, sigma_exact);
    sigma_exact *= (1./F.Det());

    mfem::GridFunction sigma(&dg_space);
    CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy>(u, phi, material, sigma);

    // Test assertions for Eringen's formulation

    REQUIRE_THAT(S[0], Catch::Matchers::WithinAbs(S_exact(0,0), 1e-12)); 
    REQUIRE_THAT(S[1], Catch::Matchers::WithinAbs(S_exact(0,1), 1e-12)); 
    REQUIRE_THAT(S[2], Catch::Matchers::WithinAbs(S_exact(1,0), 1e-12)); 
    REQUIRE_THAT(S[3], Catch::Matchers::WithinAbs(S_exact(1,1), 1e-12));

    REQUIRE_THAT(P[0], Catch::Matchers::WithinAbs(P_exact(0,0), 1e-12)); 
    REQUIRE_THAT(P[1], Catch::Matchers::WithinAbs(P_exact(0,1), 1e-12)); 
    REQUIRE_THAT(P[2], Catch::Matchers::WithinAbs(P_exact(1,0), 1e-12)); 
    REQUIRE_THAT(P[3], Catch::Matchers::WithinAbs(P_exact(1,1), 1e-12));

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(sigma_exact(0,0), 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs(sigma_exact(0,1), 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs(sigma_exact(1,0), 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs(sigma_exact(1,1), 1e-12));
    
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps);
    
    S_exact = 0.;
    S_exact(0,0) += (lambda_c + tau_c) * (E[0] + E[3]);
    S_exact(0,0) += 2. * (mu_c + sigma_c) * E[0];
    S_exact(0,0) += eta_c * (Eps[0] + Eps[3]);
    S_exact(0,0) += (nu_c + kappa_c) * Eps[0];

    S_exact(0,1) += 2. * (mu_c + sigma_c ) * E[1];
    S_exact(0,1) += nu_c * Eps[1] + kappa_c * Eps[2]; // Different from Eringen

    S_exact(1,0) += 2. * (mu_c + sigma_c ) * E[2];
    S_exact(1,0) += kappa_c * Eps[1] + nu_c * Eps[2]; // Different from Eringen

    S_exact(1,1) += (lambda_c + tau_c) * (E[0] + E[3]);
    S_exact(1,1) += 2. * (mu_c + sigma_c) * E[3];
    S_exact(1,1) += eta_c * (Eps[0] + Eps[3]);
    S_exact(1,1) += (nu_c + kappa_c) * Eps[3];

    CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK2>(u, phi, material, S);

    mfem::MultABt(S_exact, F, P_exact);

    CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK1>(u, phi, material, P);

    mfem::Mult(F, P_exact, sigma_exact);
    sigma_exact *= (1./F.Det());

    CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy>(u, phi, material, sigma);

    // Test assertions for the physical formulation

    REQUIRE_THAT(S[0], Catch::Matchers::WithinAbs(S_exact(0,0), 1e-12)); 
    REQUIRE_THAT(S[1], Catch::Matchers::WithinAbs(S_exact(0,1), 1e-12)); 
    REQUIRE_THAT(S[2], Catch::Matchers::WithinAbs(S_exact(1,0), 1e-12)); 
    REQUIRE_THAT(S[3], Catch::Matchers::WithinAbs(S_exact(1,1), 1e-12));

    REQUIRE_THAT(P[0], Catch::Matchers::WithinAbs(P_exact(0,0), 1e-12)); 
    REQUIRE_THAT(P[1], Catch::Matchers::WithinAbs(P_exact(0,1), 1e-12)); 
    REQUIRE_THAT(P[2], Catch::Matchers::WithinAbs(P_exact(1,0), 1e-12)); 
    REQUIRE_THAT(P[3], Catch::Matchers::WithinAbs(P_exact(1,1), 1e-12));

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(sigma_exact(0,0), 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs(sigma_exact(0,1), 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs(sigma_exact(1,0), 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs(sigma_exact(1,1), 1e-12));
}

TEST_CASE("Micromorphic Isotropic Finite Deformation Symmetric Stress")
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

    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps);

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
    CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2>(u, phi, material, Sigma);

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto Pi_exact = mfem::DenseMatrix(2);
    mfem::MultABt(Sigma_exact, F, Pi_exact);

    mfem::GridFunction Pi(&dg_space);
    CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1>(u, phi, material, Pi);

    auto s_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, Pi_exact, s_exact);
    s_exact *= (1./F.Det());

    mfem::GridFunction s(&dg_space);
    CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy>(u, phi, material, s);

    // Test assertions for Eringen's formulation

    REQUIRE_THAT(Sigma[0], Catch::Matchers::WithinAbs(Sigma_exact(0,0), 1e-12)); 
    REQUIRE_THAT(Sigma[1], Catch::Matchers::WithinAbs(Sigma_exact(0,1), 1e-12)); 
    REQUIRE_THAT(Sigma[2], Catch::Matchers::WithinAbs(Sigma_exact(1,0), 1e-12)); 
    REQUIRE_THAT(Sigma[3], Catch::Matchers::WithinAbs(Sigma_exact(1,1), 1e-12));

    REQUIRE_THAT(Pi[0], Catch::Matchers::WithinAbs(Pi_exact(0,0), 1e-12)); 
    REQUIRE_THAT(Pi[1], Catch::Matchers::WithinAbs(Pi_exact(0,1), 1e-12)); 
    REQUIRE_THAT(Pi[2], Catch::Matchers::WithinAbs(Pi_exact(1,0), 1e-12)); 
    REQUIRE_THAT(Pi[3], Catch::Matchers::WithinAbs(Pi_exact(1,1), 1e-12));

    REQUIRE_THAT(s[0], Catch::Matchers::WithinAbs(s_exact(0,0), 1e-12)); 
    REQUIRE_THAT(s[1], Catch::Matchers::WithinAbs(s_exact(0,1), 1e-12)); 
    REQUIRE_THAT(s[2], Catch::Matchers::WithinAbs(s_exact(1,0), 1e-12)); 
    REQUIRE_THAT(s[3], Catch::Matchers::WithinAbs(s_exact(1,1), 1e-12));

    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps);

    Sigma_exact = 0.;    
    Sigma_exact(0,0) += lambda_c*(E[0] + E[3]);
    Sigma_exact(0,0) += 2.*mu_c*E[0];
    Sigma_exact(0,0) += tau_c*(Eps[0] + Eps[3]);
    Sigma_exact(0,0) += 2.*sigma_c*Eps[0];

    Sigma_exact(0,1) += 2.*mu_c*E[1];
    Sigma_exact(0,1) += sigma_c*(Eps[1] + Eps[2]);

    Sigma_exact(1,0) += 2.*mu_c*E[2];
    Sigma_exact(1,0) += sigma_c*(Eps[1] + Eps[2]);

    Sigma_exact(1,1) += lambda_c*(E[0] + E[3]);
    Sigma_exact(1,1) += 2.*mu_c*E[3];
    Sigma_exact(1,1) += tau_c*(Eps[0] + Eps[3]);
    Sigma_exact(1,1) += 2.*sigma_c*Eps[3];

    CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Physical, StressConfiguration::PK2>(u, phi, material, Sigma);

    mfem::MultABt(Sigma_exact, F, Pi_exact);

    CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Physical, StressConfiguration::PK1>(u, phi, material, Pi);

    mfem::Mult(F, Pi_exact, s_exact);
    s_exact *= (1./F.Det());

    CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy>(u, phi, material, s);

    // Test assertions for the physical formulation

    REQUIRE_THAT(Sigma[0], Catch::Matchers::WithinAbs(Sigma_exact(0,0), 1e-12)); 
    REQUIRE_THAT(Sigma[1], Catch::Matchers::WithinAbs(Sigma_exact(0,1), 1e-12)); 
    REQUIRE_THAT(Sigma[2], Catch::Matchers::WithinAbs(Sigma_exact(1,0), 1e-12)); 
    REQUIRE_THAT(Sigma[3], Catch::Matchers::WithinAbs(Sigma_exact(1,1), 1e-12));

    REQUIRE_THAT(Pi[0], Catch::Matchers::WithinAbs(Pi_exact(0,0), 1e-12)); 
    REQUIRE_THAT(Pi[1], Catch::Matchers::WithinAbs(Pi_exact(0,1), 1e-12)); 
    REQUIRE_THAT(Pi[2], Catch::Matchers::WithinAbs(Pi_exact(1,0), 1e-12)); 
    REQUIRE_THAT(Pi[3], Catch::Matchers::WithinAbs(Pi_exact(1,1), 1e-12));

    REQUIRE_THAT(s[0], Catch::Matchers::WithinAbs(s_exact(0,0), 1e-12)); 
    REQUIRE_THAT(s[1], Catch::Matchers::WithinAbs(s_exact(0,1), 1e-12)); 
    REQUIRE_THAT(s[2], Catch::Matchers::WithinAbs(s_exact(1,0), 1e-12)); 
    REQUIRE_THAT(s[3], Catch::Matchers::WithinAbs(s_exact(1,1), 1e-12));
}

TEST_CASE("Micromorphic Isotropic Finite Deformation Double Stress")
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

    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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

    mfem::GridFunction M(&dg_space);
    CalcMicromorphicIsotropicDoubleStress<StressConfiguration::PK2>(u, phi, material, M);

    mfem::GridFunction Mu(&dg_space);
    CalcMicromorphicIsotropicDoubleStress<StressConfiguration::PK1>(u, phi, material, Mu);

    mfem::GridFunction m(&dg_space);
    CalcMicromorphicIsotropicDoubleStress<StressConfiguration::Cauchy>(u, phi, material, m);

    double M_111 = (2.*tau1_c + 2.*tau2_c + tau3_c + tau4_c + 2.*tau5_c + tau6_c + tau7_c 
                    + 2.*tau8_c + tau9_c + tau10_c + tau11_c)*dphi*(1.+delta);
    double M_112 = (tau2_c + tau5_c + tau6_c)*dphi*(1.+delta);
    double M_121 = (tau1_c + tau4_c + tau5_c)*dphi*(1.+delta);
    double M_122 = (tau1_c + tau2_c + tau3_c)*dphi*(1.+delta);
    double M_211 = (tau1_c + tau2_c + tau3_c)*dphi*(1.+delta);
    double M_212 = (tau1_c + tau4_c + tau5_c)*dphi*(1.+delta);
    double M_221 = (tau2_c + tau5_c + tau6_c)*dphi*(1.+delta);
    double M_222 = (2.*tau1_c + 2.*tau2_c + tau3_c + tau4_c + 2.*tau5_c + tau6_c + tau7_c 
                    + 2.*tau8_c + tau9_c + tau10_c + tau11_c)*dphi*(1.+delta);

    REQUIRE_THAT(M[0], Catch::Matchers::WithinAbs(M_111, 1e-12));
    REQUIRE_THAT(M[1], Catch::Matchers::WithinAbs(M_112, 1e-12));
    REQUIRE_THAT(M[2], Catch::Matchers::WithinAbs(M_121, 1e-12));
    REQUIRE_THAT(M[3], Catch::Matchers::WithinAbs(M_122, 1e-12));
    REQUIRE_THAT(M[4], Catch::Matchers::WithinAbs(M_211, 1e-12));
    REQUIRE_THAT(M[5], Catch::Matchers::WithinAbs(M_212, 1e-12));
    REQUIRE_THAT(M[6], Catch::Matchers::WithinAbs(M_221, 1e-12));
    REQUIRE_THAT(M[7], Catch::Matchers::WithinAbs(M_222, 1e-12));

    REQUIRE_THAT(Mu[0], Catch::Matchers::WithinAbs((M_111*(1.+dphi/2.)*(1.+delta)), 1e-12));
    REQUIRE_THAT(Mu[1], Catch::Matchers::WithinAbs((M_112*(1.+dphi/2.)*(1.+delta)), 1e-12));
    REQUIRE_THAT(Mu[2], Catch::Matchers::WithinAbs((M_121*(1.+dphi/2.)*(1.+delta)), 1e-12));
    REQUIRE_THAT(Mu[3], Catch::Matchers::WithinAbs((M_122*(1.+dphi/2.)*(1.+delta)), 1e-12));
    REQUIRE_THAT(Mu[4], Catch::Matchers::WithinAbs((M_211*(1.+dphi/2.)*(1.+delta)), 1e-12));
    REQUIRE_THAT(Mu[5], Catch::Matchers::WithinAbs((M_212*(1.+dphi/2.)*(1.+delta)), 1e-12));
    REQUIRE_THAT(Mu[6], Catch::Matchers::WithinAbs((M_221*(1.+dphi/2.)*(1.+delta)), 1e-12));
    REQUIRE_THAT(Mu[7], Catch::Matchers::WithinAbs((M_222*(1.+dphi/2.)*(1.+delta)), 1e-12));   

    REQUIRE_THAT(m[0], Catch::Matchers::WithinAbs((M_111*(1.+dphi/2.)), 1e-12));
    REQUIRE_THAT(m[1], Catch::Matchers::WithinAbs((M_112*(1.+dphi/2.)), 1e-12));
    REQUIRE_THAT(m[2], Catch::Matchers::WithinAbs((M_121*(1.+dphi/2.)), 1e-12));
    REQUIRE_THAT(m[3], Catch::Matchers::WithinAbs((M_122*(1.+dphi/2.)), 1e-12));
    REQUIRE_THAT(m[4], Catch::Matchers::WithinAbs((M_211*(1.+dphi/2.)), 1e-12));
    REQUIRE_THAT(m[5], Catch::Matchers::WithinAbs((M_212*(1.+dphi/2.)), 1e-12));
    REQUIRE_THAT(m[6], Catch::Matchers::WithinAbs((M_221*(1.+dphi/2.)), 1e-12));
    REQUIRE_THAT(m[7], Catch::Matchers::WithinAbs((M_222*(1.+dphi/2.)), 1e-12));   
}

TEST_CASE("Isotropic Micromorphic Finite Deformation Helmholtz Free Energy")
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

    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps_gf);

    mfem::GridFunction Gamma_gf(&dg_space_3);
    CalcMicromorphicNonlinearDoubleStrain(u, phi, Gamma_gf);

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

    double exact_Eringen_free_energy = lambda_c * E_trace * E_trace / 2.;
    exact_Eringen_free_energy += mu_c * E_contraction;
    exact_Eringen_free_energy += (eta_c - tau_c) * Eps_trace * Eps_trace / 2.;
    exact_Eringen_free_energy += (kappa_c - sigma_c) * Eps_contraction / 2.;
    exact_Eringen_free_energy += (nu_c - sigma_c) * Eps_contraction_T / 2.;
    exact_Eringen_free_energy += (tau1_c*(term1a + term1b) + tau2_c*(term2a + term2b)) / 2.;
    exact_Eringen_free_energy += (tau3_c*term3 + tau4_c*term4 + tau5_c*(term5a + term5b)) / 2.;
    exact_Eringen_free_energy += (tau6_c*term6 + tau7_c*term7 + tau8_c*(term8a + term8b)) / 2.;
    exact_Eringen_free_energy += (tau9_c*term9 + tau10_c*term10 + tau11_c*term11) / 2.;
    exact_Eringen_free_energy += tau_c * E_trace * Eps_trace;
    exact_Eringen_free_energy += sigma_c * (E_Eps_contraction + E_Eps_contraction_T);

    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps_gf);

    for (int i=0; i<dim; i++) {for (int j=0; j<dim; j++) {Eps(i,j) = Eps_gf[dim*i+j];}}

    Eps_trace = 0.; Eps_contraction = 0.; Eps_contraction_T = 0.; E_Eps_contraction = 0.; E_Eps_contraction_T = 0.;
    
    for (int k=0; k<dim; k++)
    {
        Eps_trace += Eps(k,k);

        for (int l=0; l<dim; l++)
        {
            Eps_contraction += Eps(k,l) * Eps(k,l);
            Eps_contraction_T += Eps(k,l) * Eps(l,k);
            E_Eps_contraction  += E(k,l) * Eps(k,l);
            E_Eps_contraction_T += E(k,l) * Eps(l,k);
        }
    }

    double exact_physical_free_energy = lambda_c * E_trace * E_trace / 2.;
    exact_physical_free_energy += mu_c * E_contraction;
    exact_physical_free_energy += (eta_c - tau_c) * Eps_trace * Eps_trace / 2.;
    exact_physical_free_energy += (kappa_c - sigma_c) * Eps_contraction / 2.;
    exact_physical_free_energy += (nu_c - sigma_c) * Eps_contraction_T / 2.;
    exact_physical_free_energy += (tau1_c*(term1a + term1b) + tau2_c*(term2a + term2b)) / 2.;
    exact_physical_free_energy += (tau3_c*term3 + tau4_c*term4 + tau5_c*(term5a + term5b)) / 2.;
    exact_physical_free_energy += (tau6_c*term6 + tau7_c*term7 + tau8_c*(term8a + term8b)) / 2.;
    exact_physical_free_energy += (tau9_c*term9 + tau10_c*term10 + tau11_c*term11) / 2.;
    exact_physical_free_energy += tau_c * E_trace * Eps_trace;
    exact_physical_free_energy += sigma_c * (E_Eps_contraction + E_Eps_contraction_T);

    double Eringen_free_energy = GetMicromorphicIsotropicHelmholtzEnergy<NonlinearFormulation::Eringen>(u, phi, material);
    REQUIRE_THAT(Eringen_free_energy, Catch::Matchers::WithinAbs(exact_Eringen_free_energy, 1e-2));
    
    double physical_free_energy = GetMicromorphicIsotropicHelmholtzEnergy<NonlinearFormulation::Physical>(u, phi, material);
    REQUIRE_THAT(physical_free_energy, Catch::Matchers::WithinAbs(exact_physical_free_energy, 1e-2));
}

TEST_CASE("Micromorphic Fung Unsymmetric Stress")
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

    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps);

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
    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2, 2>(u, phi, material, S);

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P_exact = mfem::DenseMatrix(2);
    mfem::MultABt(S_exact, F, P_exact);

    mfem::GridFunction P(&dg_space);
    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1, 2>(u, phi, material, P);

    auto sigma_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, P_exact, sigma_exact);
    sigma_exact *= (1./F.Det());

    mfem::GridFunction sigma(&dg_space);
    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy, 2>(u, phi, material, sigma);

    // Relative difference is used because stress values are very large due to exponential stiffening

    REQUIRE_THAT((S[0]-S_exact(0,0))/S[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[1]-S_exact(0,1))/S[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[2]-S_exact(1,0))/S[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[3]-S_exact(1,1))/S[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((P[0]-P_exact(0,0))/P[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[1]-P_exact(0,1))/P[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[2]-P_exact(1,0))/P[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[3]-P_exact(1,1))/P[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((sigma[0]-sigma_exact(0,0))/sigma[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[1]-sigma_exact(0,1))/sigma[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[2]-sigma_exact(1,0))/sigma[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[3]-sigma_exact(1,1))/sigma[3], Catch::Matchers::WithinAbs(0., 1e-12));

    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps);

    S_exact = 0.;
    
    S_exact(0,0) += a_c * (A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1]) * std::exp(Lambda);
    S_exact(0,0) += tau_c * (E[0] + E[3]);
    S_exact(0,0) += 2. * sigma_c * E[0];
    S_exact(0,0) += eta_c * (Eps[0] + Eps[3]);
    S_exact(0,0) += (nu_c + kappa_c) * Eps[0];

    S_exact(0,1) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S_exact(0,1) += 2. * sigma_c * E[1];
    S_exact(0,1) += nu_c * Eps[1] + kappa_c * Eps[2]; // Different from Eringen

    S_exact(1,0) += a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S_exact(1,0) += 2. * sigma_c * E[2];
    S_exact(1,0) += kappa_c * Eps[1] + nu_c * Eps[2]; // Different from Eringen

    S_exact(1,1) += a_c * (A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1]) * std::exp(Lambda);
    S_exact(1,1) += tau_c * (E[0] + E[3]);
    S_exact(1,1) += 2. * sigma_c * E[3];
    S_exact(1,1) += eta_c * (Eps[0] + Eps[3]);
    S_exact(1,1) += (nu_c + kappa_c) * Eps[3];

    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK2, 2>(u, phi, material, S);

    mfem::MultABt(S_exact, F, P_exact);

    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK1, 2>(u, phi, material, P);

    mfem::Mult(F, P_exact, sigma_exact);
    sigma_exact *= (1./F.Det());

    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 2>(u, phi, material, sigma);

    // Relative difference is used because stress values are very large due to exponential stiffening

    REQUIRE_THAT((S[0]-S_exact(0,0))/S[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[1]-S_exact(0,1))/S[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[2]-S_exact(1,0))/S[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[3]-S_exact(1,1))/S[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((P[0]-P_exact(0,0))/P[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[1]-P_exact(0,1))/P[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[2]-P_exact(1,0))/P[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[3]-P_exact(1,1))/P[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((sigma[0]-sigma_exact(0,0))/sigma[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[1]-sigma_exact(0,1))/sigma[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[2]-sigma_exact(1,0))/sigma[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[3]-sigma_exact(1,1))/sigma[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Micromorphic Fung Symmetric Stress")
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

    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps);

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
    CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2, 2>(u, phi, material, Sigma);

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto Pi_exact = mfem::DenseMatrix(2);
    mfem::MultABt(Sigma_exact, F, Pi_exact);

    mfem::GridFunction Pi(&dg_space);
    CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1, 2>(u, phi, material, Pi);

    auto s_exact = mfem::DenseMatrix(2);
    mfem::Mult(F, Pi_exact, s_exact);
    s_exact *= (1./F.Det());

    mfem::GridFunction s(&dg_space);
    CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy, 2>(u, phi, material, s);

    // Relative difference is used because stress values are very large due to exponential stiffening

    REQUIRE_THAT((Sigma[0]-Sigma_exact(0,0))/Sigma[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[1]-Sigma_exact(0,1))/Sigma[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[2]-Sigma_exact(1,0))/Sigma[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[3]-Sigma_exact(1,1))/Sigma[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((Pi[0]-Pi_exact(0,0))/Pi[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[1]-Pi_exact(0,1))/Pi[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[2]-Pi_exact(1,0))/Pi[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[3]-Pi_exact(1,1))/Pi[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((s[0]-s_exact(0,0))/s[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[1]-s_exact(0,1))/s[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[2]-s_exact(1,0))/s[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[3]-s_exact(1,1))/s[3], Catch::Matchers::WithinAbs(0., 1e-12));

    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps);

    Sigma_exact = 0.;

    Sigma_exact(0,0) += a_c*(A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1])*std::exp(Lambda);
    Sigma_exact(0,0) += tau_c * (Eps[0] + Eps[3]);
    Sigma_exact(0,0) += 2.*sigma_c*Eps[0];

    Sigma_exact(0,1) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma_exact(0,1) += sigma_c*(Eps[1] + Eps[2]);

    Sigma_exact(1,0) += a_c*(A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3])*std::exp(Lambda);
    Sigma_exact(1,0) += sigma_c*(Eps[1] + Eps[2]);

    Sigma_exact(1,1) += a_c*(A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1])*std::exp(Lambda);
    Sigma_exact(1,1) += tau_c*(Eps[0] + Eps[3]);
    Sigma_exact(1,1) += 2.*sigma_c*Eps[3];

    CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::PK2, 2>(u, phi, material, Sigma);

    mfem::MultABt(Sigma_exact, F, Pi_exact);

    CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::PK1, 2>(u, phi, material, Pi);

    mfem::Mult(F, Pi_exact, s_exact);
    s_exact *= (1./F.Det());

    CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 2>(u, phi, material, s);

    // Relative difference is used because stress values are very large due to exponential stiffening

    REQUIRE_THAT((Sigma[0]-Sigma_exact(0,0))/Sigma[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[1]-Sigma_exact(0,1))/Sigma[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[2]-Sigma_exact(1,0))/Sigma[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Sigma[3]-Sigma_exact(1,1))/Sigma[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((Pi[0]-Pi_exact(0,0))/Pi[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[1]-Pi_exact(0,1))/Pi[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[2]-Pi_exact(1,0))/Pi[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((Pi[3]-Pi_exact(1,1))/Pi[3], Catch::Matchers::WithinAbs(0., 1e-12));

    REQUIRE_THAT((s[0]-s_exact(0,0))/s[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[1]-s_exact(0,1))/s[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[2]-s_exact(1,0))/s[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((s[3]-s_exact(1,1))/s[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Micromorphic Fung Helmholtz Free Energy")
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

    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1f, A2f, A3f, A4f, A5f, A6f);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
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
    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(u, phi, Eps_gf);

    mfem::GridFunction Gamma_gf(&dg_space_3);
    CalcMicromorphicNonlinearDoubleStrain(u, phi, Gamma_gf);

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

    double exact_Eringen_free_energy = (a_c/2.) * (std::exp(Lambda) - 1.);
    exact_Eringen_free_energy += (eta_c - tau_c) * Eps_trace * Eps_trace / 2.;
    exact_Eringen_free_energy += (kappa_c - sigma_c) * Eps_contraction / 2.;
    exact_Eringen_free_energy += (nu_c - sigma_c) * Eps_contraction_T / 2.;
    exact_Eringen_free_energy += (tau1_c*(term1a + term1b) + tau2_c*(term2a + term2b)) / 2.;
    exact_Eringen_free_energy += (tau3_c*term3 + tau4_c*term4 + tau5_c*(term5a + term5b)) / 2.;
    exact_Eringen_free_energy += (tau6_c*term6 + tau7_c*term7 + tau8_c*(term8a + term8b)) / 2.;
    exact_Eringen_free_energy += (tau9_c*term9 + tau10_c*term10 + tau11_c*term11) / 2.;
    exact_Eringen_free_energy += tau_c * E_trace * Eps_trace;
    exact_Eringen_free_energy += sigma_c * (E_Eps_contraction + E_Eps_contraction_T);

    CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(u, phi, Eps_gf);

    for (int i=0; i<dim; i++) {for (int j=0; j<dim; j++) {Eps(i,j) = Eps_gf[dim*i+j];}}

    Eps_trace = 0.; Eps_contraction = 0.; Eps_contraction_T = 0.; E_Eps_contraction = 0.; E_Eps_contraction_T = 0.;
    
    for (int k=0; k<dim; k++)
    {
        Eps_trace += Eps(k,k);

        for (int l=0; l<dim; l++)
        {
            Eps_contraction += Eps(k,l) * Eps(k,l);
            Eps_contraction_T += Eps(k,l) * Eps(l,k);
            E_Eps_contraction  += E(k,l) * Eps(k,l);
            E_Eps_contraction_T += E(k,l) * Eps(l,k);
        }
    }

    double exact_physical_free_energy = (a_c/2.) * (std::exp(Lambda) - 1.);
    exact_physical_free_energy += (eta_c - tau_c) * Eps_trace * Eps_trace / 2.;
    exact_physical_free_energy += (kappa_c - sigma_c) * Eps_contraction / 2.;
    exact_physical_free_energy += (nu_c - sigma_c) * Eps_contraction_T / 2.;
    exact_physical_free_energy += (tau1_c*(term1a + term1b) + tau2_c*(term2a + term2b)) / 2.;
    exact_physical_free_energy += (tau3_c*term3 + tau4_c*term4 + tau5_c*(term5a + term5b)) / 2.;
    exact_physical_free_energy += (tau6_c*term6 + tau7_c*term7 + tau8_c*(term8a + term8b)) / 2.;
    exact_physical_free_energy += (tau9_c*term9 + tau10_c*term10 + tau11_c*term11) / 2.;
    exact_physical_free_energy += tau_c * E_trace * Eps_trace;
    exact_physical_free_energy += sigma_c * (E_Eps_contraction + E_Eps_contraction_T);

    double Eringen_free_energy = GetMicromorphicFungHelmholtzEnergy<NonlinearFormulation::Eringen, 2>(u, phi, material);
    REQUIRE_THAT(Eringen_free_energy, Catch::Matchers::WithinAbs(exact_Eringen_free_energy, 1e-2));
    
    double physical_free_energy = GetMicromorphicFungHelmholtzEnergy<NonlinearFormulation::Physical, 2>(u, phi, material);
    REQUIRE_THAT(physical_free_energy, Catch::Matchers::WithinAbs(exact_physical_free_energy, 1e-2));
}

TEST_CASE("Forbenius Tensor Norm")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();
    
    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);
    auto scalar_H1_space = mfem::FiniteElementSpace(&mesh, &phi_ec, 1);

    auto phi = mfem::GridFunction(&phi_space);
    for (int i=0; i<phi.Size(); i++) {phi[i] = i;}

    auto Forbenius_phi = mfem::GridFunction(&scalar_H1_space);
    CalcForbeniusNorm(phi, Forbenius_phi);

    REQUIRE_THAT(Forbenius_phi[0], Catch::Matchers::WithinAbs(std::sqrt(224.), 1e-8));
    REQUIRE_THAT(Forbenius_phi[1], Catch::Matchers::WithinAbs(std::sqrt(276.), 1e-8));
    REQUIRE_THAT(Forbenius_phi[2], Catch::Matchers::WithinAbs(std::sqrt(336.), 1e-8));
    REQUIRE_THAT(Forbenius_phi[3], Catch::Matchers::WithinAbs(std::sqrt(404.), 1e-8));
}
