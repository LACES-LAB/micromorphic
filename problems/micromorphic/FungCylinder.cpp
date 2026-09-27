#include "mfem.hpp"
#include "micromorphic.hpp"
#include <cmath>
#include <iostream>
#include <string>
#include <memory>

double psi = 0.0873, theta = 0.1745, H = 0.03;

void u_bottom(const mfem::Vector& x, double factor, mfem::Vector& u)
{
    u.SetSize(3);

    const double X = x[0];
    const double Y = x[1];
    const double rho = H / (2.*psi);

    u[0] = X * (std::cos(-theta) - 1.) - Y * std::sin(-theta);
    u[1] = (rho + Y) * (std::cos(psi) - 1.);
    u[1] += X * std::sin(-theta) + Y * (std::cos(-theta) - 1.);
    u[2] = -(rho + Y) * std::sin(psi) + H/2.;
    
    u *= factor;
}

void u_top(const mfem::Vector& x, double factor, mfem::Vector& u)
{
    u.SetSize(3);

    const double X = x[0];
    const double Y = x[1];
    const double rho = H / (2.*psi);

    u[0] = X * (std::cos(theta) - 1.) - Y * std::sin(theta);
    u[1] = (rho + Y) * (std::cos(psi) - 1.);
    u[1] += X * std::sin(theta) + Y * (std::cos(theta) - 1.);
    u[2] = (rho + Y) * std::sin(psi) - H/2.;
    
    u *= factor;
}

void phi_bottom(const mfem::Vector& x, double factor, mfem::Vector& phi)
{
    phi.SetSize(9);

    phi[0] = std::cos(-theta) - 1.;
    phi[1] = -std::sin(-theta);
    phi[2] = 0.;
    phi[3] = std::sin(-theta);
    phi[4] = (std::cos(psi) - 1.) + (std::cos(-theta) - 1.);
    phi[5] = 0.;
    phi[6] = 0.;
    phi[7] = -std::sin(psi);
    phi[8] = 0.;

    //double denominator = (std::pow(std::sin(theta), 2) + std::cos(psi) * std::cos(theta) + std::pow(std::cos(theta), 2) - std::cos(theta));
    //phi[0] = -(std::cos(theta) - 1.) * (std::cos(psi) + std::cos(theta) - 1.) / denominator;
    //phi[0] -= std::pow(std::sin(theta), 2) / denominator;
    //phi[1] = -(std::cos(psi) + std::cos(theta) - 2.) * std::sin(theta) / denominator;
    //phi[1] += (std::cos(psi) + std::cos(theta) - 1.) * std::sin(theta) / denominator;
    //phi[2] = std::sin(psi) * std::sin(theta) / denominator;
    //phi[3] = (std::cos(theta) - 1.) * std::sin(theta) / denominator;
    //phi[3] -= std::sin(theta) * std::cos(theta) / denominator;
    //phi[4] = -(std::cos(psi) + std::cos(theta) - 2.) * std::cos(theta) / denominator;
    //phi[4] -= std::pow(std::sin(theta), 2) / denominator;
    //phi[5] = std::sin(psi) * std::cos(theta) / denominator;
    //phi[8] = phi[7] = phi[6] = 0.;

    phi *= factor;
}

void phi_top(const mfem::Vector& x, double factor, mfem::Vector& phi)
{
    phi.SetSize(9);

    phi[0] = std::cos(theta) - 1.;
    phi[1] = -std::sin(theta);
    phi[2] = 0.;
    phi[3] = std::sin(theta);
    phi[4] = (std::cos(psi) - 1.) + (std::cos(theta) - 1.);
    phi[5] = 0.;
    phi[6] = 0.;
    phi[7] = std::sin(psi);
    phi[8] = 0.;

    //double denominator = (std::pow(std::sin(theta), 2) + std::cos(psi) * std::cos(theta) + std::pow(std::cos(theta), 2) - std::cos(theta));
    //phi[0] = -(std::cos(theta) - 1.) * (std::cos(psi) + std::cos(theta) - 1.) / denominator;
    //phi[0] -= std::pow(std::sin(theta), 2) / denominator;
    //phi[1] = (std::cos(psi) + std::cos(theta) - 2.) * std::sin(theta) / denominator;
    //phi[1] -= (std::cos(psi) + std::cos(theta) - 1.) * std::sin(theta) / denominator;
    //phi[2] = std::sin(psi) * std::sin(theta) / denominator;
    //phi[3] = -(std::cos(theta) - 1.) * std::sin(theta) / denominator;
    //phi[3] += std::sin(theta) * std::cos(theta) / denominator;
    //phi[4] = -(std::cos(psi) + std::cos(theta) - 2.) * std::cos(theta) / denominator;
    //phi[4] -= std::pow(std::sin(theta), 2) / denominator;
    //phi[5] = -std::sin(psi) * std::cos(theta) / denominator;
    //phi[8] = phi[7] = phi[6] = 0.;

    phi *= factor;
}

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    
    // I/O parameters
    std::string mesh_file, field_result_file, disp_grad_result_file;
    
    // Load stepping
    int num_increments = 1;

    // Boundary condition type for the micro displacement gradient 
    int bc_type = 0;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&mesh_file, "-mf", "--mesh_file", "Mesh file");
    args.AddOption(&field_result_file, "-frf", "--field_result_file", "Field (vtk) result file name");
    args.AddOption(&disp_grad_result_file, "-dgrf", "--disp_grad_result_file", "Displacement gradient result file");
    args.AddOption(&a, "-a", "--a", "a");
    args.AddOption(&A1, "-A1", "--A1", "A1");
    args.AddOption(&A2, "-A2", "--A2", "A2");
    args.AddOption(&A3, "-A3", "--A3", "A3");
    args.AddOption(&A4, "-A4", "--A4", "A4");
    args.AddOption(&A5, "-A5", "--A5", "A5");
    args.AddOption(&A6, "-A6", "--A6", "A6");
    args.AddOption(&A7, "-A7", "--A7", "A7");
    args.AddOption(&A8, "-A8", "--A8", "A8");
    args.AddOption(&A9, "-A9", "--A9", "A9");
    args.AddOption(&A10, "-A10", "--A10", "A10");
    args.AddOption(&A11, "-A11", "--A11", "A11");
    args.AddOption(&A12, "-A12", "--A12", "A12");
    args.AddOption(&A13, "-A13", "--A13", "A13");
    args.AddOption(&A14, "-A14", "--A14", "A14");
    args.AddOption(&A15, "-A15", "--A15", "A15");
    args.AddOption(&A16, "-A16", "--A16", "A16");
    args.AddOption(&A17, "-A17", "--A17", "A17");
    args.AddOption(&A18, "-A18", "--A18", "A18");
    args.AddOption(&A19, "-A19", "--A19", "A19");
    args.AddOption(&A20, "-A20", "--A20", "A20");
    args.AddOption(&A21, "-A21", "--A21", "A21");
    args.AddOption(&eta, "-eta", "--eta", "eta");
    args.AddOption(&nu, "-nu", "--nu", "nu");
    args.AddOption(&kappa, "-kappa", "--kappa", "kappa");
    args.AddOption(&tau, "-tau", "--tau", "tau");
    args.AddOption(&sigma, "-sigma", "--sigma", "sigma");
    args.AddOption(&tau1, "-tau1", "--tau1", "tau1");
    args.AddOption(&tau2, "-tau2", "--tau2", "tau2");
    args.AddOption(&tau3, "-tau3", "--tau3", "tau3");
    args.AddOption(&tau4, "-tau4", "--tau4", "tau4");
    args.AddOption(&tau5, "-tau5", "--tau5", "tau5");
    args.AddOption(&tau6, "-tau6", "--tau6", "tau6");
    args.AddOption(&tau7, "-tau7", "--tau7", "tau7");
    args.AddOption(&tau8, "-tau8", "--tau8", "tau8");
    args.AddOption(&tau9, "-tau9", "--tau9", "tau9");
    args.AddOption(&tau10, "-tau10", "--tau10", "tau10");
    args.AddOption(&tau11, "-tau11", "--tau11", "tau11");
    args.AddOption(&psi, "-psi", "--psi", "Half bending angle in radians");
    args.AddOption(&theta, "-theta", "--theta", "Half torsion angle in radians");
    args.AddOption(&num_increments, "-i", "--increments", "Number of load increments");
    args.AddOption(&bc_type, "-bct", "--bc_type", "0 = zero phi, 1 = approx phi, 2 = numerical phi");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    mfem::Mesh mesh = mfem::Mesh(mesh_file.c_str(), 1, 1);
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
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11,
                            A12, A13, A14, A15, A16, A17, A18, A19, A20, A21);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3, tau4, 
                                tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::vector<std::unique_ptr<EssentialBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(1, u_bottom));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, u_top));

    std::unique_ptr<mfem::GridFunction> Grad_u, phi_bc;

    switch (bc_type)
    {
        case 0:
            ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, 0.));
            ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0.));
            break;
        case 1: 
            ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, phi_bottom));
            ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, phi_top));
            break;
        case 2:
            Grad_u = std::make_unique<mfem::GridFunction>(&phi_space);
            //phi_bc = std::make_unique<mfem::GridFunction>(&phi_space);
            ReadH1DisplacementGradient(disp_grad_result_file, *Grad_u);
            //CalcPhysicalMinHelmholtzPhi(material, *Grad_u, *phi_bc);
            ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, *Grad_u));
            ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, *Grad_u));
            break;
        default:
            MFEM_ABORT("unkown boundary condition type");
    }

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material, NonlinearFormulation::Physical));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);

    auto cns = CustomNewtonSolver(true);
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-6);
    cns.SetMaxIter(40);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_scalar_space = mfem::FiniteElementSpace(&mesh, &dg_ec, 1);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto E = mfem::GridFunction(&dg_tensor_space);
    CalcGreenLagrangeStrain(u, E);

    auto sigma_ = mfem::GridFunction(&dg_tensor_space);
    CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 3>(u, phi, material, sigma_);

    auto vm_stress = mfem::GridFunction(&dg_scalar_space);
    CalcVonMisesStress(sigma_, vm_stress);

    auto scalar_H1_space = mfem::FiniteElementSpace(&mesh, &phi_ec, 1);
    auto Forbenius_phi = mfem::GridFunction(&scalar_H1_space);
    CalcForbeniusNorm(phi, Forbenius_phi);

    std::ofstream file(field_result_file);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    E.SaveVTK(file, "E", 0);
    sigma_.SaveVTK(file, "sigma", 0);
    vm_stress.SaveVTK(file, "VonMises", 0);
    Forbenius_phi.SaveVTK(file, "Forbenius_phi", 0);
    file.close();

    return 0;
}
