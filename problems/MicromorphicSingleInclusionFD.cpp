#include <fstream>
#include <string>
#include "mfem.hpp"
#include "micromorphic.hpp"
#include <cmath>

double r_inc = 0.001;
double u_r = -0.32*r_inc;

double u_x(double x, double y, double z) {return u_r*x/r_inc;}
double u_y(double x, double y, double z) {return u_r*y/r_inc;}

// phi functions are solution to zero couple strain at the boundary 
double phi_xx(double x, double y, double z) 
{
    double phi_xx = u_r*(-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(x,2) + u_r*std::pow(x,2) + u_r*std::pow(y,2));
    phi_xx /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x,2) - u_r*std::pow(y,2)));
    return phi_xx;
}
double phi_xy(double x, double y, double z) 
{
    double phi_xy = r_inc*u_r*x*y;
    phi_xy /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x,2) - u_r*std::pow(y,2)));
    return phi_xy;
}
double phi_yy(double x, double y, double z) 
{
    double phi_yy = u_r*(-std::pow(r_inc,3) - std::pow(r_inc,2)*u_r + r_inc*std::pow(y,2) + u_r*std::pow(x,2) + u_r*std::pow(y,2));
    phi_yy /= ((r_inc + u_r)*(std::pow(r_inc,3) + std::pow(r_inc,2)*u_r - u_r*std::pow(x,2) - u_r*std::pow(y,2)));
    return phi_yy;
}

int main(int argc, char** argv)
{   
    auto lambda = mfem::ConstantCoefficient(8e6);
    auto mu = mfem::ConstantCoefficient(2e6);
    auto eta = mfem::ConstantCoefficient(8e6);
    auto nu = mfem::ConstantCoefficient(0.);
    auto kappa = mfem::ConstantCoefficient(2e6);
    auto tau = mfem::ConstantCoefficient(0.);
    auto sigma = mfem::ConstantCoefficient(0.);
    double ls = 3.*r_inc/2.;
    auto tau1 = mfem::ConstantCoefficient(0.);
    auto tau2 = mfem::ConstantCoefficient(0.);
    auto tau3 = mfem::ConstantCoefficient(8e6*std::pow(ls,2));
    auto tau4 = mfem::ConstantCoefficient(0.);
    auto tau5 = mfem::ConstantCoefficient(0.);
    auto tau6 = mfem::ConstantCoefficient(0.);
    auto tau7 = mfem::ConstantCoefficient(2e6*std::pow(ls,2));
    auto tau8 = mfem::ConstantCoefficient(0.);
    auto tau9 = mfem::ConstantCoefficient(0.);
    auto tau10 = mfem::ConstantCoefficient(0.);
    auto tau11 = mfem::ConstantCoefficient(0.);

    MicromorphicMaterial MicroMat;
    MicroMat.SetEringenProperties(lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2, tau3,
                                    tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11);

    std::string MeshFile = "../meshes/CoarseSingleInclusionFarField.msh";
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

    std::vector<EssentialBoundaryCondition> ess_bcs;
    ess_bcs.emplace_back(EssentialBoundaryCondition(0, 0, 0, &u_x));
    ess_bcs.emplace_back(EssentialBoundaryCondition(0, 0, 1, &u_y));
    ess_bcs.emplace_back(EssentialBoundaryCondition(1, 0, 0, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(1, 0, 1, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 0, &phi_xx));
    ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 1, &phi_xy));
    ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 2, &phi_xy));
    ess_bcs.emplace_back(EssentialBoundaryCondition(0, 1, 3, &phi_yy));
    ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 0, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 1, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 2, 0.));
    ess_bcs.emplace_back(EssentialBoundaryCondition(1, 1, 3, 0.));

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddDomainIntegrator(new FiniteDeformationMicromorphicIntegrator(MicroMat));
    B.SetEssentialBoundaryConditions(ess_bcs, b, x);

    auto cns = CustomNewtonSolver();
    cns.SetOperator(B);
    cns.SetRelTol(1e-10);
    cns.SetAbsTol(1e-6);
    cns.SetMaxIter(20);
    cns.SetPrintLevel(1);
    cns.SolveSteppedTotalLagrangian(33, b, x);

    mfem::GridFunction u, phi;
    u.MakeRef(&u_space, x.GetBlock(0), 0);
    phi.MakeRef(&phi_space, x.GetBlock(1), 0);

    std::string filename = "../results/FiniteDeformation/single_inclusion_micromorphic_result.vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    phi.SaveVTK(file, "phi", 0);
    file.close();
    
    return 0;
}
