#include <fstream>
#include <string>
#include <chrono>
#include <filesystem>
#include "mfem.hpp"
#include "affine.hpp"

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6;
    
    // Right edge displacement
    double u_x;
    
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
    args.AddOption(&u_x, "-u", "--u", "Right Displacement");
    args.AddOption(&num_increments, "-i", "--increments", "Number of Load Increments");
    args.Parse();
    if (!args.Good())
    {
       args.PrintUsage(std::cout);
       return 1;
    }

    auto start = std::chrono::system_clock::now();

    mfem::Mesh mesh = mfem::Mesh(mesh_file, 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    mfem::GridFunction u(&u_space);
    u = 0.;
    mfem::GridFunction f(&u_space);
    f = 0.;

    auto material = AffineFungMaterial(a, A1, A2, A3, A4, A5, A6);

    std::vector<std::unique_ptr<DisplacementBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, u_x, 0));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, 0., 1));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(4, 0.));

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

    auto end = std::chrono::system_clock::now();
    std::chrono::duration<double> elapsed = end - start;

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto E = mfem::GridFunction(&dg_tensor_space);
    CalcGreenLagrangeStrain(u, E);

    auto S = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungPK2Stress<2>(u, material, S);

    auto P = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungPK1Stress<2>(u, material, P);
                        
    auto sigma = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungCauchyStress<2>(u, material, sigma);
    
    double free_energy = GetAffineFungHelmholtzEnergy<2>(u, material);

    std::ofstream file(VTK_result_file);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    E.SaveVTK(file, "E", 0);
    S.SaveVTK(file, "S", 0);
    P.SaveVTK(file, "P", 0);
    sigma.SaveVTK(file, "sigma", 0);
    file.close();

    if (std::filesystem::exists(CSV_result_file))
    {
        std::ofstream file_stream(CSV_result_file, std::ios::app);
        file_stream << u_x << ", " << free_energy << "\n";
        file_stream.close();
    } 
    else 
    {
        std::ofstream file_stream(CSV_result_file);
        file_stream << "# Total Helmholtz free energy for each strain\n";
        file_stream << u_x << ", " << free_energy << "\n";
        file_stream.close();
    }

    return 0;
}
