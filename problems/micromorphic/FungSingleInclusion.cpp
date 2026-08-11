#include "mfem.hpp"
#include "micromorphic.hpp"
#include <string>
#include <fstream>
#include <cmath>
#include <filesystem>

// Inclusion radius and radial displacement 
double r_inc, u_r;

void u_inc(const mfem::Vector& x, double factor, mfem::Vector& u) 
{
    u.SetSize(2);
    u[0] = u_r * x[0] / r_inc;
    u[1] = u_r * x[1] / r_inc;
    u *= factor;
}

void phi_inc(const mfem::Vector& x, double factor, mfem::Vector& phi)
{
    // phi functions result in 0 couple strain on the boundary
    phi.SetSize(4);
    //phi[0] = u_r * (1./r_inc - std::pow(x[0], 2) / std::pow(r_inc, 3));
    //phi[1] = u_r * -(x[0] * x[1] / std::pow(r_inc, 3));
    //phi[2] = u_r * -(x[0] * x[1] / std::pow(r_inc, 3));
    //phi[3] = u_r * (1./r_inc - std::pow(x[1], 2) / std::pow(r_inc, 3));

    phi[0] = u_r * (-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(x[0],2) + u_r*std::pow(x[0],2) + u_r*std::pow(x[1],2));
    phi[0] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x[0],2) - u_r*std::pow(x[1],2)));
    phi[1] = r_inc * u_r * x[0] * x[1];
    phi[1] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x[0],2) - u_r*std::pow(x[1],2)));
    phi[2] = r_inc * u_r * x[0] * x[1];
    phi[2] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x[0],2) - u_r*std::pow(x[1],2)));
    phi[3] = u_r * (-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(x[1],2) + u_r*std::pow(x[0],2) + u_r*std::pow(x[1],2));
    phi[3] /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x[0],2) - u_r*std::pow(x[1],2)));
    phi *= factor;
}

int main(int argc, char** argv)
{
    // Material Parameters
    double a, A1, A2, A3, A4, A5, A6;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    
    // I/O parameters
    std::string mesh_file, VTK_result_file, CSV_result_file;
    
    // Number of load steps
    int num_increments = 1;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&mesh_file, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&VTK_result_file, "-vtkrf", "--VTKResultFile", "VTK result file for fields");
    args.AddOption(&CSV_result_file, "-csvrf", "--CSVResultFile", "CSV result file for free energy");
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
    args.AddOption(&num_increments, "-i", "--increments", "Number of load increments");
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
    material.SetFungProps(a, A1, A2, A3, A4, A5, A6);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3, tau4, 
                                tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::vector<std::unique_ptr<EssentialBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(1, u_inc));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(1, phi_inc));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, 0.));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(2, 0.));

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-6);
    cns.SetMaxIter(40);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    double free_energy = GetMicromorphicFungHelmholtzEnergy<2>(u, phi, material);

    std::ofstream file(VTK_result_file);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    file.close();

    if (std::filesystem::exists(CSV_result_file))
    {
        std::ofstream file_stream(CSV_result_file, std::ios::app);
        file_stream << u_r << ", " << free_energy << "\n";
        file_stream.close();
    } 
    else 
    {
        std::ofstream file_stream(CSV_result_file);
        file_stream << "# Total Helmholtz free energy for each radial displacement\n";
        file_stream << u_r << ", " << free_energy << "\n";
        file_stream.close();
    }
    
    return 0;
}
