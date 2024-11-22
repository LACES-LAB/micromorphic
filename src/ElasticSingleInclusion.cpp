#include <fstream>
#include <string>
#include "mfem.hpp"

int main(int argc, char *argv[])
{
    // Initialize command line option parameters
    double L, M;
    std::string MeshFile, ResultDirectory;
    double InclusionRadius = 0.001;
    double RadialDisplacement = 0.;
    double RadialForce = 0.;
    double tol = 1e-12;

    // Populate the above parameters from the command line
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-M", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-R", "--ResultDirectory", "Result Directory");
    args.AddOption(&L, "-l", "--lambda", "Lambda");
    args.AddOption(&M, "-m", "--mu", "Mu");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result Directory");  
    args.AddOption(&InclusionRadius, "-ri", "--InclusionRadius", "Inclusion Radius");
    args.AddOption(&RadialDisplacement, "-d", "--RadialDisplacement", "Radial Inclusion Displacement");
    args.AddOption(&RadialForce, "-f", "--RadialForce", "Radial Inclusion Force");
    args.Parse();

    // Turn mu and lambda values into coefficients
    auto mu = mfem::ConstantCoefficient(M);
    auto lambda = mfem::ConstantCoefficient(L);

    // Create mesh for the elastic problem
    mfem::Mesh *mesh = new mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh->SpaceDimension();

    // Define type and order of FE space for u
    auto *u_ec = new mfem::H1_FECollection(3, dim, mfem::BasisType::GaussLobatto);
    auto *u_space = new mfem::FiniteElementSpace(mesh, u_ec, dim);

    // Define solution grid function
    auto u = mfem::GridFunction(u_space);
    u = 0.0;
    auto f = mfem::GridFunction(u_space);
    f = 0.0;

    // Set zero u boundary conditions for the far field boundary 
    mfem::Array<int> bc_u(mesh->bdr_attributes.Max()), bc_dof_list_u;
    bc_u = 0;
    bc_u[1] = 1;
    u_space->GetEssentialTrueDofs(bc_u, bc_dof_list_u);

    // Set inclusion radial boundary conditions in cartestian coordinates for u
    mfem::Array<int> vdofs;
    mfem::DenseMatrix NodeCoords;
    for(int bdr_el=0; bdr_el<u_space->GetNBE(); bdr_el++)
    {
        const mfem::FiniteElement *BE = u_space->GetBE(bdr_el);
        int dof = BE->GetDof();
        
        NodeCoords.SetSize(dim, dof);
        NodeCoords = 0.0;
        
        mfem::ElementTransformation *Tr = u_space->GetBdrElementTransformation(bdr_el);
        const mfem::IntegrationRule nodes = BE->GetNodes(); 
        Tr->Transform(nodes, NodeCoords);

        vdofs.SetSize(dim*dof);
        u_space->GetBdrElementVDofs(bdr_el, vdofs);

        for(int ii=0; ii<dof; ii++)
        { 
            double r = std::sqrt(std::pow(NodeCoords(0, ii), 2) + std::pow(NodeCoords(1, ii), 2));
            if (std::abs(r - InclusionRadius) < tol)
            {
                if (std::abs(RadialDisplacement) > tol)
                {
                    u[vdofs[ii]] = RadialDisplacement * NodeCoords(0, ii) / r;
                    u[vdofs[ii+dof]] = RadialDisplacement * NodeCoords(1,ii) / r;

                    bc_dof_list_u.Append(vdofs[ii]);
                    bc_dof_list_u.Append(vdofs[ii+dof]);
                }
                else if (std::abs(RadialForce) > tol)
                {
                    f[vdofs[ii]] = RadialForce * NodeCoords(0, ii) / r;
                    f[vdofs[ii+dof]] = RadialForce * NodeCoords(1, ii) / r;
                }
            }
        }
    }
    bc_dof_list_u.Sort();

    // Form the stiffness matrix 
    auto *a = new mfem::BilinearForm(u_space);
    a->AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
    a->Assemble();

    // Form the linear system
    mfem::SparseMatrix A;
    mfem::Vector B, X;   
    a->FormLinearSystem(bc_dof_list_u, u, f, A, X, B);

    // Solve the linear system and recover the solution to GridFunction u
    auto UMF_solver = mfem::UMFPackSolver(A, true);
    UMF_solver.Mult(B, X);
    a->RecoverFEMSolution(X, f, u);

    // Define DG space for displacement gradient 
    auto *dg_ec = new mfem::DG_FECollection(0, dim, mfem::BasisType::GaussLegendre);
    auto *dg_space = new mfem::FiniteElementSpace(mesh, dg_ec, dim*dim);

    // Compute displacement gradient
    mfem::GridFunction disp_grad(dg_space);
    mfem::DenseMatrix dNdeta, dNdx; 
    int NE = u_space->GetNE();
    disp_grad = 0.0;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);

        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);

        vdofs.SetSize(dim*dof);
        u.FESpace()->GetElementVDofs(el,vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            for(int ii=0; ii<dim; ii++)
            {
                for(int jj=0; jj<dim; jj++)
                {
                    for(int kk=0; kk<dof;kk++)
                    {
                        disp_grad[el+(dim*ii+jj)*NE] += int_point.weight * dNdx(kk,jj) * u[vdofs[kk+ii*dof]];
                    }
                }
            }
        }
    }

    // Save the displacement result on mesh with u FE space order 
    std::string filename = ResultDirectory + "elastic_result.vtk";
    std::ofstream file(filename);
    file.precision(16);
    mesh->PrintVTK(file, 0);
    u.SaveVTK(file, "u", 0);
    disp_grad.SaveVTK(file, "disp_grad", 0);
    file.close();

    delete mesh;
    delete u_ec, u_space;
    delete a;
    delete dg_ec, dg_space;

    return 0;
}
