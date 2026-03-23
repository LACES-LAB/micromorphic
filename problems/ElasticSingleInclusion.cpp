#include <fstream>
#include <string>
#include "mfem.hpp"

int main(int argc, char *argv[])
{
    // Material parameters
    double lambda, mu;
    
    // Simulation parameters
    std::string MeshFile, ResultFile;
    double r_inc = 0.001;
    double u_r = -0.03*r_inc;
    double tol = 1e-12;

    // Parse command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-mf", "--MeshFile", "Mesh file");
    args.AddOption(&ResultFile, "-rd", "--ResultFile", "Result file");
    args.AddOption(&lambda, "-lambda", "--lambda", "lambda");
    args.AddOption(&mu, "-mu", "--mu", "mu");  
    args.AddOption(&r_inc, "-r_inc", "--InclusionRadius", "Inclusion radius");
    args.AddOption(&u_r, "-u_r", "--RadialDisplacement", "Inclusion radial contraction");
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

        for(int i=0; i<dof; i++)
        { 
            double r = std::sqrt(std::pow(NodeCoords(0, i), 2) + std::pow(NodeCoords(1, i), 2));
            if (std::abs(r - r_inc) < tol)
            {
                u[vdofs[i]] = u_r * NodeCoords(0, i) / r;
                u[vdofs[i+dof]] = u_r * NodeCoords(1,i) / r;
                bc_dof_list_u.Append(vdofs[i]);
                bc_dof_list_u.Append(vdofs[i+dof]);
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

    std::ofstream file(ResultFile);
    file.precision(16);
    mesh.PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    file.close();

    return 0;
}
