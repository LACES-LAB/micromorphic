#include "mfem.hpp"
#include "micromorphic.hpp"
#include <string>
#include <fstream>

int main(int argc, char** argv)
{
    // Material Parameters
    double lambda, mu, eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    
    // Boundary conditions for outer edge
    double u_bdr = 0., f_bdr = 0.;
    
    // I/O parameters
    std::string MeshFile, ResultFile;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultFile, "-rf", "--ResultFile", "Result File");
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
    args.AddOption(&u_bdr, "-u", "--Displacement", "Displacement");
    args.AddOption(&f_bdr, "-f", "--Force", "Force");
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

    auto lambda_coeff = mfem::ConstantCoefficient(lambda);
    auto mu_coeff = mfem::ConstantCoefficient(mu);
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

    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda_coeff, mu_coeff, eta_coeff, nu_coeff, kappa_coeff, 
                                    tau_coeff, sigma_coeff, tau1_coeff, tau2_coeff, tau3_coeff,
                                    tau4_coeff, tau5_coeff, tau6_coeff, tau7_coeff, tau8_coeff,
                                    tau_coeff, tau10_coeff, tau11_coeff);

    std::vector<EssentialBoundaryCondition> ess_bcs;
    
    ess_bcs.emplace_back(EssentialBoundaryCondition(4, 0, 1, 0.)); // Horizontal centerline fixed in y
    ess_bcs.emplace_back(EssentialBoundaryCondition(5, 0, 0, 0.)); // Vertical centerline fixed in x
    
    // Zero micro displacement at the center point
    mfem::Vector center({0.5, 0.5});
    ess_bcs.emplace_back(EssentialBoundaryCondition(center, 1, 0, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(center, 1, 1, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(center, 1, 2, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(center, 1, 3, 0.));

    std::vector<TractionBoundaryCondition> tr_bcs;

    if (u_bdr != 0. && f_bdr == 0.)
    {
        ess_bcs.emplace_back(EssentialBoundaryCondition(0, 0, 1, -u_bdr)); // Bottom edge is displaced downwards
        ess_bcs.emplace_back(EssentialBoundaryCondition(1, 0, 0, u_bdr)); // Right edge is displaced rightwards 
        ess_bcs.emplace_back(EssentialBoundaryCondition(2, 0, 1, u_bdr)); // Top edge is displaced upwards 
        ess_bcs.emplace_back(EssentialBoundaryCondition(3, 0, 0, -u_bdr)); // Left edge is displaced leftwards

        // Zero micro displacement gradient on all edges 
        ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 0, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 1, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 2, 0.));
        //ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 3, 0.));
        //ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 0, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 1, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 2, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 3, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(2, 1, 0, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(2, 1, 1, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(2, 1, 2, 0.));
        //ess_bcs.emplace_back(EssentialBoundaryCondition(2, 1, 3, 0.));
        //ess_bcs.emplace_back(EssentialBoundaryCondition(3, 1, 0, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(3, 1, 1, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(3, 1, 2, 0.));
        ess_bcs.emplace_back(EssentialBoundaryCondition(3, 1, 3, 0.));
    }
    else if (u_bdr == 0. && f_bdr != 0.)
    {
        tr_bcs.emplace_back(TractionBoundaryCondition(0, 0, 1, -f_bdr)); // Bottom edge has downward force
        tr_bcs.emplace_back(TractionBoundaryCondition(1, 0, 0, f_bdr)); // Right edge has rightward force
        tr_bcs.emplace_back(TractionBoundaryCondition(2, 0, 1, f_bdr)); // Top edge has upward force
        tr_bcs.emplace_back(TractionBoundaryCondition(3, 0, 0, -f_bdr)); // Left edge has leftward force 
    }
    else {MFEM_ABORT("Force and displacement boundary conditions applied.");}

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);
    B.AddBoundaryIntegrator(new FDMicromorphicTractionIntegrator());
    B.SetTractionBoundaryConditions(tr_bcs);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-10);
    cns.SetAbsTol(1e-6);
    cns.SetMaxIter(100);
    cns.SetPrintLevel(1);
    cns.Mult(b,x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    mfem::GridFunction E(&dg_space);
    CalcGreenLagrangeStrain(u, E);

    mfem::GridFunction Eps(&dg_space);
    CalcEringenFDCoupleStrain(u, phi, Eps);

    mfem::GridFunction s(&dg_space);
    CalcEringenFDUnsymCauchyStress(u, E, Eps, MicroMat, s);

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    s.SaveVTK(file, "s", 0);
    file.close();
    
    return 0;
}
