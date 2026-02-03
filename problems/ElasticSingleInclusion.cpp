#include <fstream>
#include <string>
#include "mfem.hpp"

int main(int argc, char *argv[])
{
    // Material parameters
    double lambda, mu;
    
    // Simulation parameters
    std::string MeshFile, ResultDirectory;
    double InclusionRadius = 0.001;
    double RadialDisplacement = 0.;
    double tol = 1e-12;

    // Parse command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result Directory");
    args.AddOption(&lambda, "-lambda", "--lambda", "lambda");
    args.AddOption(&mu, "-mu", "--mu", "mu");  
    args.AddOption(&InclusionRadius, "-ir", "--InclusionRadius", "Inclusion Radius");
    args.AddOption(&RadialDisplacement, "-d", "--RadialDisplacement", "Radial Inclusion Displacement");
    args.Parse();

    auto mu_coeff = mfem::ConstantCoefficient(mu);
    auto lambda_coeff = mfem::ConstantCoefficient(lambda);

    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.SpaceDimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto);
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto dg_ec = mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto dg_space = mfem::FiniteElementSpace(&mesh, &dg_ec, dim*dim);

    auto u = mfem::GridFunction(&u_space);
    u = 0.;
    auto f = mfem::GridFunction(&u_space);
    f = 0.;

    mfem::Array<int> bc_u(mesh.bdr_attributes.Max()), bc_dof_list_u;
    bc_u = 0;
    bc_u[1] = 1;
    u_space.GetEssentialTrueDofs(bc_u, bc_dof_list_u);

    mfem::Array<int> vdofs;
    mfem::DenseMatrix NodeCoords;
    for(int bdr_el=0; bdr_el<u_space.GetNBE(); bdr_el++)
    {
        const mfem::FiniteElement *BE = u_space.GetBE(bdr_el);
        int dof = BE->GetDof();
        
        NodeCoords.SetSize(dim, dof);
        NodeCoords = 0.;
        
        mfem::ElementTransformation *Tr = u_space.GetBdrElementTransformation(bdr_el);
        const mfem::IntegrationRule nodes = BE->GetNodes(); 
        Tr->Transform(nodes, NodeCoords);

        vdofs.SetSize(dim*dof);
        u_space.GetBdrElementVDofs(bdr_el, vdofs);

        for(int ii=0; ii<dof; ii++)
        { 
            double r = std::sqrt(std::pow(NodeCoords(0, ii), 2) + std::pow(NodeCoords(1, ii), 2));
            if (std::abs(r - InclusionRadius) < tol)
            {
                u[vdofs[ii]] = RadialDisplacement * NodeCoords(0, ii) / r;
                u[vdofs[ii+dof]] = RadialDisplacement * NodeCoords(1,ii) / r;
                bc_dof_list_u.Append(vdofs[ii]);
                bc_dof_list_u.Append(vdofs[ii+dof]);
            }
        }
    }
    bc_dof_list_u.Sort();

    auto a = mfem::BilinearForm(&u_space);
    a.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda_coeff, mu_coeff));
    a.Assemble();

    mfem::SparseMatrix A;
    mfem::Vector B, X;   
    a.FormLinearSystem(bc_dof_list_u, u, f, A, X, B);

    auto UMF_solver = mfem::UMFPackSolver(A, true);
    UMF_solver.Mult(B, X);
    a.RecoverFEMSolution(X, f, u);

    std::string filename = ResultDirectory + "elastic_result.vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    file.close();

    return 0;
}
