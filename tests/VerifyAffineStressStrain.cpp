#include "mfem.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "affine.hpp"
#include "TestMaterialProperties.hpp"

TEST_CASE("Displacement Gradient (affine)")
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

TEST_CASE("Green Lagrange Strain (affine)")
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

TEST_CASE("Von Mises Stress (affine)")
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

TEST_CASE("Affine Isotropic PK2 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    auto S_exact = mfem::DenseMatrix(2);
    S_exact = 0.;
    
    S_exact(0,0) += lambda_c * (E[0] + E[3]);
    S_exact(0,0) += 2. * mu_c * E[0];
    S_exact(0,1) += 2. * mu_c * E[1];
    S_exact(1,0) += 2. * mu_c * E[2];
    S_exact(1,1) += lambda_c * (E[0] + E[3]);
    S_exact(1,1) += 2. * mu_c * E[3];

    auto material = AffineIsotropicMaterial(lambda, mu);

    mfem::GridFunction S(&dg_space);
    CalcAffineIsotropicPK2Stress(u, material, S);

    REQUIRE_THAT(S[0], Catch::Matchers::WithinAbs(S_exact(0,0), 1e-12)); 
    REQUIRE_THAT(S[1], Catch::Matchers::WithinAbs(S_exact(0,1), 1e-12)); 
    REQUIRE_THAT(S[2], Catch::Matchers::WithinAbs(S_exact(1,0), 1e-12)); 
    REQUIRE_THAT(S[3], Catch::Matchers::WithinAbs(S_exact(1,1), 1e-12));
}

TEST_CASE("Affine Isotropic PK1 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    auto S = mfem::DenseMatrix(2);
    S = 0.;
    
    S(0,0) += lambda_c * (E[0] + E[3]);
    S(0,0) += 2. * mu_c * E[0];
    S(0,1) += 2. * mu_c * E[1];
    S(1,0) += 2. * mu_c * E[2];
    S(1,1) += lambda_c * (E[0] + E[3]);
    S(1,1) += 2. * mu_c * E[3];

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P_exact = mfem::DenseMatrix(2);
    mfem::MultABt(S, F, P_exact);

    auto material = AffineIsotropicMaterial(lambda, mu);

    mfem::GridFunction P(&dg_space);
    CalcAffineIsotropicPK1Stress(u, material, P);

    REQUIRE_THAT(P[0], Catch::Matchers::WithinAbs(P_exact(0,0), 1e-12)); 
    REQUIRE_THAT(P[1], Catch::Matchers::WithinAbs(P_exact(0,1), 1e-12)); 
    REQUIRE_THAT(P[2], Catch::Matchers::WithinAbs(P_exact(1,0), 1e-12)); 
    REQUIRE_THAT(P[3], Catch::Matchers::WithinAbs(P_exact(1,1), 1e-12));
}

TEST_CASE("Affine Isotropic Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;

    double delta = 0.2;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    auto S = mfem::DenseMatrix(2);
    S = 0.;
    
    S(0,0) += lambda_c * (E[0] + E[3]);
    S(0,0) += 2. * mu_c * E[0];
    S(0,1) += 2. * mu_c * E[1];
    S(1,0) += 2. * mu_c * E[2];
    S(1,1) += lambda_c * (E[0] + E[3]);
    S(1,1) += 2. * mu_c * E[3];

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

    auto material = AffineIsotropicMaterial(lambda, mu);

    mfem::GridFunction sigma(&dg_space);
    CalcAffineIsotropicCauchyStress(u, material, sigma);

    REQUIRE_THAT(sigma[0], Catch::Matchers::WithinAbs(sigma_exact(0,0), 1e-12)); 
    REQUIRE_THAT(sigma[1], Catch::Matchers::WithinAbs(sigma_exact(0,1), 1e-12)); 
    REQUIRE_THAT(sigma[2], Catch::Matchers::WithinAbs(sigma_exact(1,0), 1e-12)); 
    REQUIRE_THAT(sigma[3], Catch::Matchers::WithinAbs(sigma_exact(1,1), 1e-12));
}

TEST_CASE("Affine Isotropic Helmholtz Free Energy")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space_2 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    // Displacement and micro displacement gradient fields are intentionally symmetric about the 
    // center point of the element such that the approxmation matches

    double delta = 0.1;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[7] = u[3] = u[0] = -delta;
    u[15] = u[12] = u[11] = delta;
    u[13] = u[10] = u[9] = -delta;

    mfem::GridFunction E_gf(&dg_space_2);
    CalcGreenLagrangeStrain(u, E_gf);

    mfem::DenseMatrix E(dim);

    for (int i=0; i<dim; i++)
    {
        for (int j=0; j<dim; j++)
        {
            E(i,j) = E_gf[dim*i+j];
        }
    }

    double lambda_c = lambda.constant;
    double mu_c = mu.constant;
    double E_trace = 0., E_contraction = 0.;

    for (int k=0; k<dim; k++)
    {
        E_trace += E(k,k);

        for (int l=0; l<dim; l++)
        {
            E_contraction += E(k,l) * E(k,l);
        }
    }

    double exact_free_energy = mu_c * E_contraction + lambda_c * E_trace * E_trace / 2.;
    
    auto material = AffineIsotropicMaterial(lambda, mu);
    double free_energy = GetAffineIsotropicHelmholtzEnergy(u, material);
    
    REQUIRE_THAT(free_energy, Catch::Matchers::WithinAbs(exact_free_energy, 1e-2));
}

TEST_CASE("Affine Fung PK2 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto S_exact = mfem::DenseMatrix(2);    
    S_exact(0,0) = a_c * (A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1]) * std::exp(Lambda);
    S_exact(0,1) = a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S_exact(1,0) = a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S_exact(1,1) = a_c * (A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1]) * std::exp(Lambda);

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);

    mfem::GridFunction S(&dg_space);
    CalcAffineFungPK2Stress<2>(u, material, S);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((S[0]-S_exact(0,0))/S[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[1]-S_exact(0,1))/S[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[2]-S_exact(1,0))/S[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((S[3]-S_exact(1,1))/S[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Affine Fung PK1 Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto S = mfem::DenseMatrix(2);
    S(0,0) = a_c * (A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1]) * std::exp(Lambda);
    S(0,1) = a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(1,0) = a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(1,1) = a_c * (A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1]) * std::exp(Lambda);

    auto F = mfem::DenseMatrix(2);
    F(0,0) = 1. + delta;
    F(0,1) = delta/2.;
    F(1,0) = delta/2.;
    F(1,1) = 1. + delta;

    auto P_exact = mfem::DenseMatrix(2);
    mfem::MultABt(S, F, P_exact);

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);

    mfem::GridFunction P(&dg_space);
    CalcAffineFungPK1Stress<2>(u, material, P);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((P[0]-P_exact(0,0))/P[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[1]-P_exact(0,1))/P[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[2]-P_exact(1,0))/P[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((P[3]-P_exact(1,1))/P[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Affine Fung Cauchy Stress")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    const int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;

    double delta = 0.15;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[14] = u[12] = u[6] = u[1] = delta;
    u[11] = u[2] = 3.*delta/2.;
    u[16] = u[10] = u[4] = u[3] = delta/2.;
    u[13] = u[7] = delta/4.;
    u[15] = u[5] = 5.*delta/4.;
    u[17] = u[8] = 3.*delta/4.;

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    double Lambda = A1f_c*std::pow(E[0], 2);
    Lambda += A2f_c*std::pow(E[3], 2);
    Lambda += 2.*A3f_c*E[0]*E[3];
    Lambda += A4f_c*std::pow(E[1], 2);
    Lambda += 2.*A5f_c*E[1]*E[0];
    Lambda += 2.*A6f_c*E[1]*E[3];
    
    auto S = mfem::DenseMatrix(2);
    S(0,0) = a_c * (A1f_c*E[0] + A3f_c*E[3] + A5f_c*E[1]) * std::exp(Lambda);
    S(0,1) = a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(1,0) = a_c * (A4f_c*E[1] + A5f_c*E[0] + A6f_c*E[3]) * std::exp(Lambda);
    S(1,1) = a_c * (A2f_c*E[3] + A3f_c*E[0] + A6f_c*E[1]) * std::exp(Lambda);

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

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);

    mfem::GridFunction sigma(&dg_space);
    CalcAffineFungCauchyStress<2>(u, material, sigma);

    // Relative difference is used because stress values are very large due to exponential stiffening
    REQUIRE_THAT((sigma[0]-sigma_exact(0,0))/sigma[0], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[1]-sigma_exact(0,1))/sigma[1], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[2]-sigma_exact(1,0))/sigma[2], Catch::Matchers::WithinAbs(0., 1e-12)); 
    REQUIRE_THAT((sigma[3]-sigma_exact(1,1))/sigma[3], Catch::Matchers::WithinAbs(0., 1e-12));
}

TEST_CASE("Affine Fung Helmholtz Free Energy")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space_2 = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    // Displacement and micro displacement gradient fields are intentionally symmetric about the 
    // center point of the element such that the approxmation matches

    double delta = 0.1;
    mfem::GridFunction u(&u_space);
    u = 0.;
    u[5] = u[2] = u[1] = delta;
    u[7] = u[3] = u[0] = -delta;
    u[15] = u[12] = u[11] = delta;
    u[13] = u[10] = u[9] = -delta;

    mfem::GridFunction E_gf(&dg_space_2);
    CalcGreenLagrangeStrain(u, E_gf);

    mfem::DenseMatrix E(dim);

    for (int i=0; i<dim; i++)
    {
        for (int j=0; j<dim; j++)
        {
            E(i,j) = E_gf[dim*i+j];
        }
    }
    
    double a_c = a.constant;
    double A1f_c = A1f.constant;
    double A2f_c = A2f.constant;
    double A3f_c = A3f.constant;
    double A4f_c = A4f.constant;
    double A5f_c = A5f.constant;
    double A6f_c = A6f.constant;

    double Lambda = A1f_c*std::pow(E(0,0), 2);
    Lambda += A2f_c*std::pow(E(1,1), 2);
    Lambda += 2.*A3f_c*E(0,0)*E(1,1);
    Lambda += A4f_c*std::pow(E(0,1), 2);
    Lambda += 2.*A5f_c*E(0,1)*E(0,0);
    Lambda += 2.*A6f_c*E(0,1)*E(1,1);

    double free_energy = (a_c/2.) * (std::exp(Lambda) - 1.);

    auto material = AffineFungMaterial(a, A1f, A2f, A3f, A4f, A5f, A6f);
    double computed_free_energy = GetAffineFungHelmholtzEnergy<2>(u, material);
    
    REQUIRE_THAT(computed_free_energy, Catch::Matchers::WithinAbs(free_energy, 1e-2));
}
