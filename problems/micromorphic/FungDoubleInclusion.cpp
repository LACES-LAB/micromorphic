#include <fstream>
#include <string>
#include "mfem.hpp"
#include "micromorphic.hpp"
#include <cmath>

double r_inc, u_r, inc_spacing;

void u_inc1(const mfem::Vector& x, double factor, mfem::Vector &u)
{
    u.SetSize(2);
    double x_p = x[0] + inc_spacing/2.;
    u[0] = u_r * x_p / r_inc;
    u[1] = u_r * x[1] / r_inc;
    u *= factor;
}

void u_inc2(const mfem::Vector& x, double factor, mfem::Vector &u)
{
    u.SetSize(2);
    double x_p = x[0] - inc_spacing/2.;
    u[0] = u_r * x_p / r_inc;
    u[1] = u_r * x[1] / r_inc;
    u *= factor;
}

void phi_inc1(const mfem::Vector& x, double factor, mfem::Vector &phi)
{
    // phi functions result in 0 couple strain on the boundary
    phi.SetSize(4);
    phi = 0.;
    double x_p = x[0] + inc_spacing/2.;
    /*
    phi[0] = u_r * (1./r_inc - std::pow(x_p, 2) / std::pow(r_inc, 3));
    phi[1] = u_r * -(x_p * x[1] / std::pow(r_inc, 3));
    phi[2] = u_r * -(x_p * x[1] / std::pow(r_inc, 3));
    phi[3] = u_r * (1./r_inc - std::pow(x[1], 2) / std::pow(r_inc, 3));
    */
    
    phi[0] = u_r * (-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(x_p,2) + u_r*std::pow(x_p,2) + u_r*std::pow(x[1],2));
    phi[0] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    phi[1] = r_inc * u_r * x_p * x[1];
    phi[1] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    phi[2] = r_inc * u_r * x_p * x[1];
    phi[2] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    phi[3] = u_r * (-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(x[1],2) + u_r*std::pow(x_p,2) + u_r*std::pow(x[1],2));
    phi[3] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    
    phi *= factor;
}

void phi_inc2(const mfem::Vector& x, double factor, mfem::Vector &phi)
{
    // phi functions result in 0 couple strain on the boundary
    phi.SetSize(4);
    phi = 0.;
    double x_p = x[0] - inc_spacing/2.;
    /*
    phi[0] = u_r * (1./r_inc - std::pow(x_p, 2) / std::pow(r_inc, 3));
    phi[1] = u_r * -(x_p * x[1] / std::pow(r_inc, 3));
    phi[2] = u_r * -(x_p * x[1] / std::pow(r_inc, 3));
    phi[3] = u_r * (1./r_inc - std::pow(x[1], 2) / std::pow(r_inc, 3));
    */
    
    phi[0] = u_r * (-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(x_p,2) + u_r*std::pow(x_p,2) + u_r*std::pow(x[1],2));
    phi[0] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    phi[1] = r_inc * u_r * x_p * x[1];
    phi[1] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    phi[2] = r_inc * u_r * x_p * x[1];
    phi[2] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    phi[3] = u_r * (-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(x[1],2) + u_r*std::pow(x_p,2) + u_r*std::pow(x[1],2));
    phi[3] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x_p,2) - u_r*std::pow(x[1],2)));
    
    phi *= factor;
}

int main(int argc, char** argv)
{   
    // Material Parameters
    double a, A1, A2, A3, A4, A5, A6;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    
    // I/O parameters
    std::string MeshFile, ResultFile;
    int num_increments;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh file");
    args.AddOption(&ResultFile, "-rf", "--ResultFile", "Resultfile");
    args.AddOption(&a, "-a", "--a", "a");
    args.AddOption(&A1, "-A1", "--A1", "A1");
    args.AddOption(&A2, "-A2", "--A2", "A2");
    args.AddOption(&A3, "-A3", "--A3", "A3");
    args.AddOption(&A4, "-A4", "--A4", "A4");
    args.AddOption(&A5, "-A5", "--A5", "A5");
    args.AddOption(&A6, "-A6", "--A6", "A6");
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
    args.AddOption(&r_inc, "-r_inc", "--InclusionRadius", "Inclusion radius");
    args.AddOption(&u_r, "-u_r", "--RadialDisplacement", "Radial displacement");
    args.AddOption(&inc_spacing, "-inc_sp", "--InclusionSpacing", "Inclusion spacing");
    args.AddOption(&num_increments, "-i", "--increments", "Number of load increments");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    auto a_coeff = mfem::ConstantCoefficient(a);
    auto A1_coeff = mfem::ConstantCoefficient(A1);
    auto A2_coeff = mfem::ConstantCoefficient(A2);
    auto A3_coeff = mfem::ConstantCoefficient(A3);
    auto A4_coeff = mfem::ConstantCoefficient(A4);
    auto A5_coeff = mfem::ConstantCoefficient(A5);
    auto A6_coeff = mfem::ConstantCoefficient(A6);
    auto eta_coeff = mfem::ConstantCoefficient(eta);
    auto nu_coeff = mfem::ConstantCoefficient(nu);
    auto kappa_coeff = mfem::ConstantCoefficient(kappa);
    auto tau_coeff = mfem::ConstantCoefficient(tau);
    auto sigma_coeff = mfem::ConstantCoefficient(sigma);
    auto tau1_coeff = mfem::ConstantCoefficient(tau1);
    auto tau2_coeff = mfem::ConstantCoefficient(tau2);
    auto tau3_coeff = mfem::ConstantCoefficient(tau3);
    auto tau4_coeff = mfem::ConstantCoefficient(tau4);
    auto tau5_coeff = mfem::ConstantCoefficient(tau5);
    auto tau6_coeff = mfem::ConstantCoefficient(tau6);
    auto tau7_coeff = mfem::ConstantCoefficient(tau7);
    auto tau8_coeff = mfem::ConstantCoefficient(tau8);
    auto tau9_coeff = mfem::ConstantCoefficient(tau9);
    auto tau10_coeff = mfem::ConstantCoefficient(tau10);
    auto tau11_coeff = mfem::ConstantCoefficient(tau11);

    FungMicromorphicMaterial MicroMat;
    MicroMat.Set2DFungProps(a_coeff, A1_coeff, A2_coeff, A3_coeff, A4_coeff, A5_coeff, A6_coeff);
    MicroMat.SetEringenProps(eta_coeff, nu_coeff, kappa_coeff, tau_coeff, sigma_coeff, tau1_coeff, 
                                tau2_coeff, tau3_coeff, tau4_coeff, tau5_coeff, tau6_coeff, 
                                tau7_coeff, tau8_coeff, tau9_coeff, tau10_coeff, tau11_coeff);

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

    std::vector<std::unique_ptr<EssentialBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(1, u_inc1));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, u_inc2));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(3, 0.));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, phi_inc1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, phi_inc2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(3, 0.));

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(MicroMat));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-6);
    cns.SetMaxIter(100);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDRelativeStrain(u, phi, Eps);

    mfem::GridFunction sigma_(&dg_space);
    CalcFungEringenFDUnsymCauchyStress<2>(u, phi, MicroMat, sigma_);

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
