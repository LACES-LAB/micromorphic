#include "mfem.hpp"
#include "micromorphic.hpp"
#include <string>
#include <fstream>

int main(int argc, char** argv)
{
    auto lambda = mfem::ConstantCoefficient(1e5);
    auto mu = mfem::ConstantCoefficient(2e6);
    auto eta = mfem::ConstantCoefficient(1e4);
    auto nu = mfem::ConstantCoefficient(0.);
    auto kappa = mfem::ConstantCoefficient(2e5);
    auto tau = mfem::ConstantCoefficient(0.);
    auto sigma = mfem::ConstantCoefficient(0.);
    auto tau1 = mfem::ConstantCoefficient(0.);
    auto tau2 = mfem::ConstantCoefficient(0.);
    auto tau3 = mfem::ConstantCoefficient(0.);
    auto tau4 = mfem::ConstantCoefficient(0.);
    auto tau5 = mfem::ConstantCoefficient(0.);
    auto tau6 = mfem::ConstantCoefficient(0.);
    auto tau7 = mfem::ConstantCoefficient(2e6*std::pow(0.0005, 2));
    auto tau8 = mfem::ConstantCoefficient(0.);
    auto tau9 = mfem::ConstantCoefficient(0.);
    auto tau10 = mfem::ConstantCoefficient(0.);
    auto tau11 = mfem::ConstantCoefficient(0.);

    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string mesh_file = "../meshes/UnitSquare_6.msh"; // Smallest mesh with 16 elements        
    mfem::Mesh mesh = mfem::Mesh(mesh_file.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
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

    double val1 = 0.4;
    double val2 = -0.3;
    double val3 = -0.03;

    mfem::Array<EssentialBC> ess_bcs;
    ess_bcs.Append(EssentialBC(1, 0, 0, val1));
    ess_bcs.Append(EssentialBC(1, 0, 1, 0.));
    ess_bcs.Append(EssentialBC(3, 0, 0, 0.));
    ess_bcs.Append(EssentialBC(3, 0, 1, 0.));
    ess_bcs.Append(EssentialBC(1, 1, 0, val2));
    ess_bcs.Append(EssentialBC(1, 1, 1, 0.));
    ess_bcs.Append(EssentialBC(1, 1, 2, 0.));
    ess_bcs.Append(EssentialBC(1, 1, 3, val3));
    ess_bcs.Append(EssentialBC(3, 1, 0, val2));
    ess_bcs.Append(EssentialBC(3, 1, 1, 0.));
    ess_bcs.Append(EssentialBC(3, 1, 2, 0.));
    ess_bcs.Append(EssentialBC(3, 1, 3, val3));

    auto B = BlockMatrixNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);
    
    auto ins = IncrementalNewtonSolver();
    ins.SetOperator(B);
    ins.SetRelTol(1e-10);
    ins.SetAbsTol(1e-6);
    ins.SetMaxIter(30);
    ins.SetPrintLevel(1);
    ins.SetScalingFactor(0.95);
    ins.SolveIncremental(40, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    std::string filename = "../results/FiniteDeformation/micromorphic_result.vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    file.close();
    
    return 0;
}
