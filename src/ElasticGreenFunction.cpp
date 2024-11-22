#include <fstream>
#include <string>
#include "mfem.hpp"

int main(int argc, char *argv[])
{
    // Initialize command line option parameters
    double L, M;
    std::string MeshFile, ResultDirectory;
    double Displacement = 0.;
    double Force = 0.;
    double tol = 1e-12;

    // Populate above paramters from the command line inputs
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&MeshFile, "-M", "--MeshFile", "Mesh File");
    args.AddOption(&ResultDirectory, "-R", "--ResultDirectory", "Result Directory");
    args.AddOption(&L, "-l", "--lambda", "Lambda");
    args.AddOption(&M, "-m", "--mu", "Mu");
    args.AddOption(&Displacement, "-d", "--Displacement", "Center Node Displacement");
    args.AddOption(&Force, "-f", "--Force", "Center Node Force");
    args.AddOption(&ResultDirectory, "-rd", "--ResultDirectory", "Result Directory");
    args.Parse();

    MFEM_VERIFY(std::abs(Displacement) < tol || std::abs(Force) < tol, 
                "Force and displacement cannot be simultaneously applied to center node.");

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
    auto f = mfem::GridFunction(u_space);

    // Set zero u boundary conditions for the far field boundary
    mfem::Array<int> bc_u(mesh->bdr_attributes.Max()), bc_dof_list_u;
    bc_u = 0;
    bc_u[1] = 1;
    u_space->GetEssentialTrueDofs(bc_u, bc_dof_list_u);

    // Set force or displacement for center point
    mfem::DenseMatrix NodeCoords;
    mfem::Array<int> vdofs;
    for(int el=0; el<u_space->GetNE(); el++)
    {
        const mfem::FiniteElement *FE = u_space->GetFE(el);
        int dof = FE->GetDof();
        
        NodeCoords.SetSize(dim, dof);
        NodeCoords = 0.0;
        
        mfem::ElementTransformation *Tr = u_space->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, NodeCoords);
        
        for (int ii=0; ii<dof; ii++)
        {
            if (std::abs(NodeCoords(0,ii)) < tol && std::abs(NodeCoords(1,ii)) < tol)
            {
                vdofs.SetSize(dim*dof);
                u_space->GetElementVDofs(el, vdofs);

                if (std::abs(Force) > tol) 
                {
                    f[vdofs[ii]] = Force; // x direction
                    goto LoopEnd;
                }
                else if (std::abs(Displacement) > tol) 
                {
                    bc_dof_list_u.Append(vdofs[ii]);
                    u[vdofs[ii]] = Displacement; // x direction
                    goto LoopEnd;
                }
            }
        }
    }
    LoopEnd:
    bc_dof_list_u.Sort();

    // Form the stiffness matrix 
    auto *a = new mfem::BilinearForm(u_space);
    a->AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
    a->Assemble();

    // Form linear system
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

    // Compute the displacement gradient 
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
