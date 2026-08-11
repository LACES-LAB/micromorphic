#include <fstream>
#include <string>
#include "mfem.hpp"
#include "affine.hpp"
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

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6;
    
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
    args.AddOption(&r_inc, "-r_inc", "--r_inc", "Inclusion radius");
    args.AddOption(&u_r, "-u_r", "--u_r", "Inclusion radial displacement");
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

    mfem::GridFunction u(&u_space);
    u = 0.;
    mfem::GridFunction f(&u_space);
    f = 0.;

    auto material = AffineFungMaterial(a, A1, A2, A3, A4, A5, A6);

    std::vector<std::unique_ptr<DisplacementBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(1, u_inc));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, 0.));

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.SetEssentialBoundaryConditions(ess_bcs, f, u);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-8);
    cns.SetMaxIter(40);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, f, u);

    double free_energy = GetAffineFungHelmholtzEnergy<2>(u, material);
    
    std::ofstream file(VTK_result_file);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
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
