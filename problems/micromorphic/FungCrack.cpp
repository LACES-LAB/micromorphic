#include <fstream>
#include <string>
#include "mfem.hpp"
#include "micromorphic.hpp"

int main(int argc, char** argv)
{
    // Material parameters
    double a, A1, A2, A3, A4, A5, A6;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;

    // Boundary conditions
    double u_y = 0., T = 0., phi_yy = 0.;
    
    // I/O parameters
    std::string MeshFile, ResultFile;
    
    // Load stepping
    int num_increments;

    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultFile, "-rf", "--ResultFile", "Result File");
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
    args.AddOption(&u_y, "-u_y", "--u_y", "Vertical top displacement");
    args.AddOption(&phi_yy, "-phi_yy", "--phi_yy", "yy micro displacement gradient");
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

    MicromorphicFungMaterial material;
    material.SetFungProps(a, A1, A2, A3, A4, A5, A6);
    material.SetEringenProps(eta, nu, kappa, tau, sigma, tau1, tau2, tau3, tau4, 
                                tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::vector<std::unique_ptr<EssentialBC>> ess_bcs;
    ess_bcs.emplace_back(std::make_unique<DisplacementBC>(7, 0.));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(7, 0., 0));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(7, 0., 1));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(7, 0., 2));
    ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(7, phi_yy, 3));

    std::vector<std::unique_ptr<TractionBC>> tr_bcs;

    if (u_y > 0.)
    {
        ess_bcs.emplace_back(std::make_unique<DisplacementBC>(5, 0., 0));
        ess_bcs.emplace_back(std::make_unique<DisplacementBC>(5, u_y, 1));
        ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(5, 0., 0));
        ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(5, 0., 1));
        ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(5, 0., 2));
        ess_bcs.emplace_back(std::make_unique<MicroDisplacementGradientBC>(5, phi_yy, 3));
    }
    else if (T > 0.)
    {
        tr_bcs.emplace_back(std::make_unique<CauchyTractionBC>(5, T, 1));
    }

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new MicromorphicFungIntegrator(material));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);

    if (T > 0.)
    {
        B.AddBoundaryIntegrator(new MicromorphicPK1TractionIntegrator());
        B.SetTractionBoundaryConditions(tr_bcs);
    }

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-12);
    cns.SetAbsTol(1e-8);
    cns.SetMaxIter(40);
    cns.SetPrintLevel(0);
    cns.SolveSteppedTotalLagrangian(num_increments, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_tensor_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto E = mfem::GridFunction(&dg_tensor_space);
    CalcGreenLagrangeStrain(u, E);
                        
    auto sigma_ = mfem::GridFunction(&dg_tensor_space);
    CalcMicromorphicFungUnsymCauchyStress<2>(u, phi, material, sigma_);

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    E.SaveVTK(file, "E", 0);
    sigma_.SaveVTK(file, "sigma", 0);
    file.close();

    return 0;
}
