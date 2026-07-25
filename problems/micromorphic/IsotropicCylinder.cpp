#include "mfem.hpp"
#include "micromorphic.hpp"
#include <cmath>
#include <iostream>
#include <string>

double psi = 0.0873, theta = 0.1745, H = 0.03;

void u_bottom(const mfem::Vector& x, double factor, mfem::Vector& u)
{
    u.SetSize(3);

    const double X = x[0];
    const double Y = x[1];
    const double Z = x[2];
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
    const double Z = x[2];
    const double rho = H / (2.*psi);

    u[0] = X * (std::cos(theta) - 1.) - Y * std::sin(theta);
    u[1] = (rho + Y) * (std::cos(psi) - 1.);
    u[1] += X * std::sin(theta) + Y * (std::cos(theta) - 1.);
    u[2] = (rho + Y) * std::sin(psi) - H/2.;
    
    u *= factor;
}
int main(int argc, char** argv)
{   
    // Material Parameters
    double lambda, mu, eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    
    // I/O parameters
    std::string MeshFile, ResultFile;

    // Load stepping
    int num_increments;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh file");
    args.AddOption(&ResultFile, "-rf", "--ResultFile", "Result file");
    args.AddOption(&lambda, "-lambda", "--lambda", "lambda");
    args.AddOption(&mu, "-mu", "--mu", "mu");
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
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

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
    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto b = mfem::BlockVector(block_offsets);
    b = 0.;
    b.SyncToBlocks();
    b.SyncFromBlocks();

    MicromorphicIsotropicMaterial material;
    material.SetEringenProps(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::vector<std::unique_ptr<EssentialBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(1, u_bottom));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, u_top));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, 0.));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0.));

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicIsotropicIntegrator(material));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-6);
    cns.SetMaxIter(20);
    cns.SetPrintLevel(1);
    cns.SolveSteppedTotalLagrangian(num_increments, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcMicromorphicRelativeStrain(u, phi, Eps);

    mfem::GridFunction sigma_(&dg_space);
    CalcMicromorphicIsotropicUnsymCauchyStress(u, phi, material, sigma_);

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    E.SaveVTK(file, "E", 0);
    Eps.SaveVTK(file, "Eps", 0);
    sigma_.SaveVTK(file, "sigma", 0);
    file.close();
    
    return 0;
}
