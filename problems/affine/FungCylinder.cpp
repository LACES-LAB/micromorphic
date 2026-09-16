#include "mfem.hpp"
#include "affine.hpp"
#include <cmath>
#include <iostream>
#include <string>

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

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21;
    
    // I/O parameters
    std::string mesh_file, field_result_file, disp_grad_result_file;
    
    // Load stepping
    int num_increments = 1;

    // Determines whether the displacement gradient .csv is saved or not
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
    args.AddOption(&psi, "-psi", "--psi", "Half bending angle in radians");
    args.AddOption(&theta, "-theta", "--theta", "Half torsion angle in radians");
    args.AddOption(&num_increments, "-i", "--increments", "Number of load increments");
    args.AddOption(&bc_type, "-bct", "--bc_type", "if 2 outputs displacement gradient .csv");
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

    auto material = AffineFungMaterial(a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11,
                                        A12, A13, A14, A15, A16, A17, A18, A19, A20, A21);

    std::vector<std::unique_ptr<DisplacementBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(1, u_bottom));
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(2, u_top));

    auto B = CustomNonlinearForm(u_space);
    B.AddDomainIntegrator(new AffineFungIntegrator(material));
    B.SetEssentialBoundaryConditions(ess_bcs, f, u);

    auto cns = CustomNewtonSolver(true);
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-8);
    cns.SetMaxIter(40);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, f, u);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_scalar_space = mfem::FiniteElementSpace(&mesh, &dg_ec, 1);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto E = mfem::GridFunction(&dg_tensor_space);
    CalcGreenLagrangeStrain(u, E);
                        
    auto sigma = mfem::GridFunction(&dg_tensor_space);
    CalcAffineFungStress<StressConfiguration::Cauchy, 3>(u, material, sigma);

    auto vm_stress = mfem::GridFunction(&dg_scalar_space);
    CalcVonMisesStress(sigma, vm_stress);

    std::ofstream file(field_result_file);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    E.SaveVTK(file, "E", 0);
    sigma.SaveVTK(file, "sigma", 0);
    vm_stress.SaveVTK(file, "VonMises", 0);
    file.close();

    if (!disp_grad_result_file.empty() && (bc_type == 2))
    {
        auto Grad_u = mfem::GridFunction(&dg_tensor_space);
        CalcDisplacementGradient(u, Grad_u);

        SaveH1DisplacementGradient(Grad_u, disp_grad_result_file);
    }

    return 0;
}
