#include "MethodOfManufacturedSolutions.hpp"

void SetBoundaryConditionValues(mfem::GridFunction& exact, mfem::Array<int>& bc_dof_list, mfem::Vector& x)
{
    for(int i=0; i<bc_dof_list.Size(); i++)
    {    
        x[bc_dof_list[i]] = exact[bc_dof_list[i]];
    }
}

void ComputeError(const mfem::Vector& solved, const mfem::GridFunction& exact, mfem::GridFunction& error)
{
    for(int i=0; i<exact.FESpace()->GetVSize(); i++)
    {
        error[i] = std::abs(solved[i] - exact[i]);
    }    
}

double ComputeTotalError(const mfem::Vector& solved, const mfem::Vector& exact)
{
    MFEM_VERIFY(solved.Size() == exact.Size(), "Solved-for and exact solutions must have the same size to compute error.");
    double total_error = 0.;
    for (int i=0; i<solved.Size(); i++) 
    {
        total_error += std::abs(solved[i] - exact[i]);
    }
    return total_error;
}

void ComputeExactDisplacements(mfem::GridFunction& u_exact)
{
    const int NE = u_exact.FESpace()->GetNE();
    const int dim = u_exact.FESpace()->GetMesh()->SpaceDimension();
    mfem::Array<int> u_vdofs;
    mfem::DenseMatrix coords;

    u_exact = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u_exact.FESpace()->GetFE(el);
        int dof = FE->GetDof();
        
        coords.SetSize(dim, dof);
        coords = 0.;
        
        mfem::ElementTransformation *Tr = u_exact.FESpace()->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, coords);

        u_vdofs.SetSize(dim*dof);
        u_exact.FESpace()->GetElementVDofs(el, u_vdofs);

        if (dim == 2)
        {
            for(int j=0; j<dof; j++)
            { 
                u_exact[u_vdofs[j]] = std::pow(coords(0,j), 3);
                u_exact[u_vdofs[j+dof]] = std::pow(coords(1,j), 3);
            }
        }
        else if (dim == 3)
        {
            for(int j=0; j<dof; j++)
            { 
                u_exact[u_vdofs[j]] = std::pow(coords(0,j), 3);
                u_exact[u_vdofs[j+dof]] = std::pow(coords(1,j), 3);
                u_exact[u_vdofs[j+2*dof]] = std::pow(coords(2,j), 3);
            }
        }
    }
}

void ComputeExactMicroDisplacementGradients(mfem::GridFunction& phi_exact)
{
    const int NE = phi_exact.FESpace()->GetNE();
    const int dim = phi_exact.FESpace()->GetMesh()->SpaceDimension();
    mfem::Array<int> phi_vdofs;
    mfem::DenseMatrix coords;

    phi_exact = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = phi_exact.FESpace()->GetFE(el);
        int dof = FE->GetDof();
        
        coords.SetSize(dim, dof);
        coords = 0.;
        
        mfem::ElementTransformation *Tr = phi_exact.FESpace()->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, coords);

        phi_vdofs.SetSize(dim*dim*dof);
        phi_exact.FESpace()->GetElementVDofs(el, phi_vdofs);

        if (dim == 2)
        {
            for(int j=0; j<dof; j++)
            {
                phi_exact[phi_vdofs[j]] = std::pow(coords(0,j), 2);
                phi_exact[phi_vdofs[j+dof]] = std::pow(coords(0,j), 2) + std::pow(coords(1,j), 2);
                phi_exact[phi_vdofs[j+2*dof]] = std::pow(coords(0,j), 2) + std::pow(coords(1,j), 2);
                phi_exact[phi_vdofs[j+3*dof]] = std::pow(coords(1,j), 2);
            }
        }
        else if (dim == 3)
        {
            for(int j=0; j<dof; j++)
            {
                phi_exact[phi_vdofs[j]] = std::pow(coords(0,j), 2);
                phi_exact[phi_vdofs[j+dof]] = std::pow(coords(0,j), 2) + std::pow(coords(1,j), 2);
                phi_exact[phi_vdofs[j+2*dof]] = std::pow(coords(0,j), 2) + std::pow(coords(2,j), 2);
                phi_exact[phi_vdofs[j+3*dof]] = std::pow(coords(0,j), 2) + std::pow(coords(1,j), 2);
                phi_exact[phi_vdofs[j+4*dof]] = std::pow(coords(1,j), 2);
                phi_exact[phi_vdofs[j+5*dof]] = std::pow(coords(1,j), 2) + std::pow(coords(2,j), 2);
                phi_exact[phi_vdofs[j+6*dof]] = std::pow(coords(0,j), 2) + std::pow(coords(2,j), 2);
                phi_exact[phi_vdofs[j+7*dof]] = std::pow(coords(1,j), 2) + std::pow(coords(2,j), 2);
                phi_exact[phi_vdofs[j+8*dof]] = std::pow(coords(2,j), 2);
            }
        }
    }
}

mfem::Vector ComputeMindlinf2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(2), f(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];

    double lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
    double mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
    double b1 = material.GetMatProp("b1")->Eval(*Tr, int_point);
    double b2 = material.GetMatProp("b2")->Eval(*Tr, int_point);
    double b3 = material.GetMatProp("b3")->Eval(*Tr, int_point);
    double g1 = material.GetMatProp("g1")->Eval(*Tr, int_point);
    double g2 = material.GetMatProp("g2")->Eval(*Tr, int_point);
    
    // f_x
    f[0] = -4.*b1*x;
    f[0] += b2*(-4.*x + 2.*y);
    f[0] += b3*(-4.*x + 2.*y);
    f[0] -= 10.*g1*x;
    f[0] += g2*(-20.*x + 4.*y);
    f[0] -= 6.*lambda*x;
    f[0] -= 12.*mu*x;

    // f_y
    f[1] = -4.*b1*y;
    f[1] += b2*(2.*x - 4.*y);
    f[1] += b3*(2.*x - 4.*y);
    f[1] -= 10.*g1*y;
    f[1] += g2*(4.*x - 20.*y);
    f[1] -= 6.*lambda*y;
    f[1] -= 12.*mu*y;
    
    return std::move(f);
}

mfem::Vector ComputeEringenf2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(2), f(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];

    double lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
    double mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
    double eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
    double nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
    double kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
    double tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
    double sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);

    // f_x
    f[0] = -8*eta*x;
    f[0] += kappa*(-8*x - 2*y); 
    f[0] -= 6*lambda*x; 
    f[0] -= 12*mu*x; 
    f[0] += nu*(-8*x - 2*y); 
    f[0] -= 12*sigma*x; 
    f[0] -= 6*tau*x;
    
    // f_y
    f[1] = -8*eta*y;
    f[1] += kappa*(-2*x - 8*y);
    f[1] -= 6*lambda*y;
    f[1] -= 12*mu*y;
    f[1] += nu*(-2*x - 8*y);
    f[1] -= 12*sigma*y;
    f[1] -= 6*tau*y;

    return std::move(f);
}

mfem::Vector ComputeMindlinPsi2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                    MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(2), Psi(3); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];

    double b1 = material.GetMatProp("b1")->Eval(*Tr, int_point);
    double b2 = material.GetMatProp("b2")->Eval(*Tr, int_point);
    double b3 = material.GetMatProp("b3")->Eval(*Tr, int_point);
    double g1 = material.GetMatProp("g1")->Eval(*Tr, int_point);
    double g2 = material.GetMatProp("g2")->Eval(*Tr, int_point);
    double A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
    double A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
    double A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
    double A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
    double A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
    double A8 = material.GetMatProp("A8")->Eval(*Tr, int_point);
    double A10 = material.GetMatProp("A10")->Eval(*Tr, int_point);
    double A11 = material.GetMatProp("A11")->Eval(*Tr, int_point);
    double A13 = material.GetMatProp("A13")->Eval(*Tr, int_point);
    double A14 = material.GetMatProp("A14")->Eval(*Tr, int_point);
    double A15 = material.GetMatProp("A15")->Eval(*Tr, int_point);

    // Psi_xx
    Psi[0] = -6*A1;
    Psi[0] -= 2*A10;
    Psi[0] -= 4*A11; 
    Psi[0] -= 2*A13; 
    Psi[0] -= 2*A14; 
    Psi[0] -= 2*A15; 
    Psi[0] -= 6*A2; 
    Psi[0] -= 4*A3; 
    Psi[0] -= 2*A4; 
    Psi[0] -= 4*A5; 
    Psi[0] -= 2*A8; 
    Psi[0] += b1*(-2*std::pow(x,2) - 2*std::pow(y,2));
    Psi[0] -= 2*b2*std::pow(x,2); 
    Psi[0] -= 2*b3*std::pow(x,2); 
    Psi[0] += g1*(-3*std::pow(x,2) - 3*std::pow(y,2));
    Psi[0] -= 6*g2*std::pow(x,2);
    
    // Psi_yy
    Psi[1] = -6*A1;
    Psi[1] -= 2*A10; 
    Psi[1] -= 4*A11; 
    Psi[1] -= 2*A13; 
    Psi[1] -= 2*A14; 
    Psi[1] -= 2*A15; 
    Psi[1] -= 6*A2; 
    Psi[1] -= 4*A3; 
    Psi[1] -= 2*A4; 
    Psi[1] -= 4*A5;
    Psi[1] -= 2*A8; 
    Psi[1] += b1*(-2*std::pow(x,2) - 2*std::pow(y,2)); 
    Psi[1] -= 2*b2*std::pow(y,2);
    Psi[1] -= 2*b3*std::pow(y,2);
    Psi[1] += g1*(-3*std::pow(x,2) - 3*std::pow(y,2));
    Psi[1] -= 6*g2*std::pow(y,2); 
    
    //Psi_xy
    Psi[2] = -4*A10;
    Psi[2] -= 4*A11;
    Psi[2] -= 2*A13;
    Psi[2] -= 4*A14;
    Psi[2] -= 2*A15;
    Psi[2] -= 2*A4;
    Psi[2] -= 4*A5;
    Psi[2] -= 2*A8;
    Psi[2] += b2*(std::pow(x,2) + std::pow(y,2));
    Psi[2] += b3*(std::pow(x,2) + std::pow(y,2));

    return std::move(Psi);
}

mfem::Vector ComputeEringenPsi2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                    MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(2), Psi(3); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];

    double eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
    double nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
    double kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
    double tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
    double sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);
    double tau1 = material.GetMatProp("tau1")->Eval(*Tr, int_point);
    double tau2 = material.GetMatProp("tau2")->Eval(*Tr, int_point);
    double tau3 = material.GetMatProp("tau3")->Eval(*Tr, int_point);
    double tau4 = material.GetMatProp("tau4")->Eval(*Tr, int_point);
    double tau5 = material.GetMatProp("tau5")->Eval(*Tr, int_point);
    double tau6 = material.GetMatProp("tau6")->Eval(*Tr, int_point);
    double tau7 = material.GetMatProp("tau7")->Eval(*Tr, int_point);
    double tau8 = material.GetMatProp("tau8")->Eval(*Tr, int_point);
    double tau9 = material.GetMatProp("tau9")->Eval(*Tr, int_point);
    double tau10 = material.GetMatProp("tau10")->Eval(*Tr, int_point);
    double tau11 = material.GetMatProp("tau11")->Eval(*Tr, int_point);

    // Psi_xx
    Psi[0] = eta*(4*std::pow(x,2) + 4*std::pow(y,2));
    Psi[0] += 4*kappa*std::pow(x,2);
    Psi[0] += 4*nu*std::pow(x,2);
    Psi[0] -= 2*sigma*std::pow(x,2);
    Psi[0] += tau*(-std::pow(x,2) - std::pow(y,2)); 
    Psi[0] -= 6*tau1;
    Psi[0] -= 2*tau10;
    Psi[0] -= 2*tau11;
    Psi[0] -= 6*tau2; 
    Psi[0] -= 4*tau3; 
    Psi[0] -= 2*tau4; 
    Psi[0] -= 4*tau5; 
    Psi[0] -= 2*tau6; 
    Psi[0] -= 2*tau7; 
    Psi[0] -= 4*tau8; 
    Psi[0] -= 2*tau9;

    // Psi_yy
    Psi[1] = eta*(4*std::pow(x,2) + 4*std::pow(y,2));
    Psi[1] += 4*kappa*std::pow(y,2);
    Psi[1] += 4*nu*std::pow(y,2); 
    Psi[1] -= 2*sigma*std::pow(y,2); 
    Psi[1] += tau*(-std::pow(x,2) - std::pow(y,2)); 
    Psi[1] -= 6*tau1;
    Psi[1] -= 2*tau10; 
    Psi[1] -= 2*tau11; 
    Psi[1] -= 6*tau2; 
    Psi[1] -= 4*tau3; 
    Psi[1] -= 2*tau4; 
    Psi[1] -= 4*tau5; 
    Psi[1] -= 2*tau6; 
    Psi[1] -= 2*tau7; 
    Psi[1] -= 4*tau8; 
    Psi[1] -= 2*tau9;

    // Psi_xy
    Psi[2] = kappa*(std::pow(x,2) + std::pow(y,2));
    Psi[2] += nu*(std::pow(x,2) + std::pow(y,2)); 
    Psi[2] += sigma*(-2*std::pow(x,2) - 2*std::pow(y,2));
    Psi[2] -= 4*tau10;
    Psi[2] -= 2*tau11; 
    Psi[2] -= 2*tau4; 
    Psi[2] -= 4*tau5; 
    Psi[2] -= 2*tau6; 
    Psi[2] -= 4*tau7; 
    Psi[2] -= 4*tau8; 
    Psi[2] -= 2*tau9;

    return std::move(Psi);
}

mfem::Vector ComputeMindlinf3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(3), f(3);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    double z = ipc[2];

    double lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
    double mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
    double b1 = material.GetMatProp("b1")->Eval(*Tr, int_point);
    double b2 = material.GetMatProp("b2")->Eval(*Tr, int_point);
    double b3 = material.GetMatProp("b3")->Eval(*Tr, int_point);
    double g1 = material.GetMatProp("g1")->Eval(*Tr, int_point);
    double g2 = material.GetMatProp("g2")->Eval(*Tr, int_point);

    // f_x
    f[0] = -4.*b1*x; 
    f[0] += b2*(-4.*x + 2.*y + 2.*z);
    f[0] += b3*(-4.*x + 2.*y + 2.*z);
    f[0] -= 10.*g1*x;
    f[0] += g2*(-20.*x + 4.*y + 4.*z);
    f[0] -= 6.*lambda*x;
    f[0] -= 12.*mu*x;
    
    // f_y
    f[1] = -4.*b1*y; 
    f[1] += b2*(2.*x - 4.*y + 2.*z);
    f[1] += b3*(2.*x - 4.*y + 2.*z); 
    f[1] -= 10.*g1*y;
    f[1] += g2*(4.*x - 20.*y + 4.*z); 
    f[1] -= 6.*lambda*y;
    f[1] -= 12.*mu*y;
    
    // f_z
    f[2] = -4.*b1*z; 
    f[2] += b2*(2.*x + 2.*y - 4.*z);
    f[2] += b3*(2.*x + 2.*y - 4.*z); 
    f[2] -= 10.*g1*z; 
    f[2] += g2*(4.*x + 4.*y - 20.*z);
    f[2] -= 6.*lambda*z; 
    f[2] -= 12.*mu*z;

    return std::move(f);
}

mfem::Vector ComputeEringenf3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(3), f(3);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    double z = ipc[2];

    double lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
    double mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
    double eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
    double nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
    double kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
    double tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
    double sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);

    // f_x
    f[0] = -8*eta*x; 
    f[0] += kappa*(-8*x - 2*y - 2*z); 
    f[0] -= 6*lambda*x; 
    f[0] -= 12*mu*x; 
    f[0] += nu*(-8*x - 2*y - 2*z);
    f[0] -= 12*sigma*x; 
    f[0] -= 6*tau*x;
    
    // f_y
    f[1] = -8*eta*y;
    f[1] += kappa*(-2*x - 8*y - 2*z);
    f[1] -= 6*lambda*y;
    f[1] -= 12*mu*y; 
    f[1] += nu*(-2*x - 8*y - 2*z);
    f[1] -= 12*sigma*y; 
    f[1] -= 6*tau*y;
    
    // f_z
    f[2] = -8*eta*z;
    f[2] += kappa*(-2*x - 2*y - 8*z); 
    f[2] -= 6*lambda*z;
    f[2] -= 12*mu*z; 
    f[2] += nu*(-2*x - 2*y - 8*z);
    f[2] -= 12*sigma*z; 
    f[2] -= 6*tau*z;

    return std::move(f);
}


mfem::Vector ComputeMindlinPsi3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                    MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(3), Psi(6); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    double z = ipc[2];

    double b1 = material.GetMatProp("b1")->Eval(*Tr, int_point);
    double b2 = material.GetMatProp("b2")->Eval(*Tr, int_point);
    double b3 = material.GetMatProp("b3")->Eval(*Tr, int_point);
    double g1 = material.GetMatProp("g1")->Eval(*Tr, int_point);
    double g2 = material.GetMatProp("g2")->Eval(*Tr, int_point);
    double A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
    double A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
    double A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
    double A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
    double A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
    double A8 = material.GetMatProp("A8")->Eval(*Tr, int_point);
    double A10 = material.GetMatProp("A10")->Eval(*Tr, int_point);
    double A11 = material.GetMatProp("A11")->Eval(*Tr, int_point);
    double A13 = material.GetMatProp("A13")->Eval(*Tr, int_point);
    double A14 = material.GetMatProp("A14")->Eval(*Tr, int_point);
    double A15 = material.GetMatProp("A15")->Eval(*Tr, int_point);
    
    // Psi_xx
    Psi[0] = -8.*A1;
    Psi[0] -= 2.*A10; 
    Psi[0] -= 4.*A11; 
    Psi[0] -= 2.*A13; 
    Psi[0] -= 2.*A14; 
    Psi[0] -= 2.*A15; 
    Psi[0] -= 8.*A2; 
    Psi[0] -= 6.*A3; 
    Psi[0] -= 2.*A4; 
    Psi[0] -= 4.*A5; 
    Psi[0] -= 2.*A8; 
    Psi[0] += b1*(-2.*std::pow(x,2) - 2.*std::pow(y,2) - 2.*std::pow(z,2)); 
    Psi[0] -= 2.*b2*std::pow(x,2);
    Psi[0] -= 2.*b3*std::pow(x,2); 
    Psi[0] += g1*(-3.*std::pow(x,2) - 3.*std::pow(y,2) - 3.*std::pow(z,2));
    Psi[0] -= 6.*g2*std::pow(x,2);

    // Psi_yy
    Psi[1] = -8.*A1;
    Psi[1] -= 2.*A10; 
    Psi[1] -= 4.*A11; 
    Psi[1] -= 2.*A13; 
    Psi[1] -= 2.*A14; 
    Psi[1] -= 2.*A15; 
    Psi[1] -= 8.*A2; 
    Psi[1] -= 6.*A3; 
    Psi[1] -= 2.*A4; 
    Psi[1] -= 4.*A5; 
    Psi[1] -= 2.*A8; 
    Psi[1] += b1*(-2.*std::pow(x,2) - 2.*std::pow(y,2) - 2.*std::pow(z,2)); 
    Psi[1] -= 2.*b2*std::pow(y,2);
    Psi[1] -= 2.*b3*std::pow(y,2); 
    Psi[1] += g1*(-3.*std::pow(x,2) - 3.*std::pow(y,2) - 3.*std::pow(z,2));
    Psi[1] -= 6.*g2*std::pow(y,2);

    // Psi_zz
    Psi[2] = -8.*A1;
    Psi[2] -= 2.*A10;
    Psi[2] -= 4.*A11; 
    Psi[2] -= 2.*A13; 
    Psi[2] -= 2.*A14; 
    Psi[2] -= 2.*A15; 
    Psi[2] -= 8.*A2; 
    Psi[2] -= 6.*A3; 
    Psi[2] -= 2.*A4; 
    Psi[2] -= 4.*A5; 
    Psi[2] -= 2.*A8; 
    Psi[2] += b1*(-2.*std::pow(x,2) - 2.*std::pow(y,2) - 2.*std::pow(z,2));
    Psi[2] -= 2.*b2*std::pow(z,2);
    Psi[2] -= 2.*b3*std::pow(z,2); 
    Psi[2] += g1*(-3.*std::pow(x,2) - 3.*std::pow(y,2) - 3.*std::pow(z,2));
    Psi[2] -= 6.*g2*std::pow(z,2);

    // Psi_yz
    Psi[3] = -4.*A10;
    Psi[3] -= 4.*A11; 
    Psi[3] -= 2.*A13; 
    Psi[3] -= 4.*A14; 
    Psi[3] -= 2.*A15; 
    Psi[3] -= 2.*A4; 
    Psi[3] -= 4.*A5; 
    Psi[3] -= 2.*A8; 
    Psi[3] += b2*(std::pow(y,2) + std::pow(z,2));
    Psi[3] += b3*(std::pow(y,2) + std::pow(z,2));

    // Psi_xz
    Psi[4] = -4.*A10;
    Psi[4] -= 4.*A11; 
    Psi[4] -= 2.*A13; 
    Psi[4] -= 4.*A14; 
    Psi[4] -= 2.*A15; 
    Psi[4] -= 2.*A4; 
    Psi[4] -= 4.*A5; 
    Psi[4] -= 2.*A8; 
    Psi[4] += b2*(std::pow(x,2) + std::pow(z,2));
    Psi[4] += b3*(std::pow(x,2) + std::pow(z,2));

    // Psi_xy
    Psi[5] = -4.*A10;
    Psi[5] -= 4.*A11; 
    Psi[5] -= 2.*A13; 
    Psi[5] -= 4.*A14; 
    Psi[5] -= 2.*A15; 
    Psi[5] -= 2.*A4; 
    Psi[5] -= 4.*A5; 
    Psi[5] -= 2.*A8; 
    Psi[5] += b2*(std::pow(x,2) + std::pow(y,2));
    Psi[5] += b3*(std::pow(x,2) + std::pow(y,2));

    return std::move(Psi);
}

mfem::Vector ComputeEringenPsi3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                   MicromorphicIsotropicMaterial& material)
{
    mfem::Vector ipc(3), Psi(6); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    double z = ipc[2];

    double eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
    double nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
    double kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
    double tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
    double sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);
    double tau1 = material.GetMatProp("tau1")->Eval(*Tr, int_point);
    double tau2 = material.GetMatProp("tau2")->Eval(*Tr, int_point);
    double tau3 = material.GetMatProp("tau3")->Eval(*Tr, int_point);
    double tau4 = material.GetMatProp("tau4")->Eval(*Tr, int_point);
    double tau5 = material.GetMatProp("tau5")->Eval(*Tr, int_point);
    double tau6 = material.GetMatProp("tau6")->Eval(*Tr, int_point);
    double tau7 = material.GetMatProp("tau7")->Eval(*Tr, int_point);
    double tau8 = material.GetMatProp("tau8")->Eval(*Tr, int_point);
    double tau9 = material.GetMatProp("tau9")->Eval(*Tr, int_point);
    double tau10 = material.GetMatProp("tau10")->Eval(*Tr, int_point);
    double tau11 = material.GetMatProp("tau11")->Eval(*Tr, int_point);

    // Psi_xx
    Psi[0] = eta*(4.*std::pow(x,2) + 4.*std::pow(y,2) + 4.*std::pow(z,2));
    Psi[0] += 4.*kappa*std::pow(x,2);
    Psi[0] += 4.*nu*std::pow(x,2); 
    Psi[0] -= 2.*sigma*std::pow(x,2);
    Psi[0] += tau*(-std::pow(x,2) - std::pow(y,2) - std::pow(z,2)); 
    Psi[0] -= 8.*tau1; 
    Psi[0] -= 2.*tau10; 
    Psi[0] -= 2.*tau11; 
    Psi[0] -= 8.*tau2; 
    Psi[0] -= 6.*tau3; 
    Psi[0] -= 2.*tau4; 
    Psi[0] -= 4.*tau5; 
    Psi[0] -= 2.*tau6; 
    Psi[0] -= 2.*tau7; 
    Psi[0] -= 4.*tau8; 
    Psi[0] -= 2.*tau9;

    // Psi_yy
    Psi[1] = eta*(4.*std::pow(x,2) + 4.*std::pow(y,2) + 4.*std::pow(z,2));
    Psi[1] += 4.*kappa*std::pow(y,2); 
    Psi[1] += 4.*nu*std::pow(y,2); 
    Psi[1] -= 2.*sigma*std::pow(y,2); 
    Psi[1] += tau*(-std::pow(x,2) - std::pow(y,2) - std::pow(z,2));
    Psi[1] -= 8.*tau1; 
    Psi[1] -= 2.*tau10; 
    Psi[1] -= 2.*tau11; 
    Psi[1] -= 8.*tau2; 
    Psi[1] -= 6.*tau3; 
    Psi[1] -= 2.*tau4; 
    Psi[1] -= 4.*tau5; 
    Psi[1] -= 2.*tau6; 
    Psi[1] -= 2.*tau7; 
    Psi[1] -= 4.*tau8; 
    Psi[1] -= 2.*tau9;

    // Psi_zz
    Psi[2] = eta*(4.*std::pow(x,2) + 4.*std::pow(y,2) + 4.*std::pow(z,2));
    Psi[2] += 4.*kappa*std::pow(z,2); 
    Psi[2] += 4.*nu*std::pow(z,2); 
    Psi[2] -= 2.*sigma*std::pow(z,2); 
    Psi[2] += tau*(-std::pow(x,2) - std::pow(y,2) - std::pow(z,2));
    Psi[2] -= 8.*tau1; 
    Psi[2] -= 2.*tau10; 
    Psi[2] -= 2.*tau11; 
    Psi[2] -= 8.*tau2; 
    Psi[2] -= 6.*tau3; 
    Psi[2] -= 2.*tau4; 
    Psi[2] -= 4.*tau5; 
    Psi[2] -= 2.*tau6; 
    Psi[2] -= 2.*tau7; 
    Psi[2] -= 4.*tau8; 
    Psi[2] -= 2.*tau9;

    // Psi_yz
    Psi[3] = kappa*(std::pow(y,2) + std::pow(z,2));
    Psi[3] += nu*(std::pow(y,2) + std::pow(z,2)); 
    Psi[3] += sigma*(-2.*std::pow(y,2) - 2.*std::pow(z,2));
    Psi[3] -= 4.*tau10; 
    Psi[3] -= 2.*tau11; 
    Psi[3] -= 2.*tau4; 
    Psi[3] -= 4.*tau5; 
    Psi[3] -= 2.*tau6; 
    Psi[3] -= 4.*tau7; 
    Psi[3] -= 4.*tau8; 
    Psi[3] -= 2.*tau9;
    
    // Psi_xz
    Psi[4] = kappa*(std::pow(x,2) + std::pow(z,2));
    Psi[4] += nu*(std::pow(x,2) + std::pow(z,2)); 
    Psi[4] += sigma*(-2.*std::pow(x,2) - 2.*std::pow(z,2)); 
    Psi[4] -= 4.*tau10; 
    Psi[4] -= 2.*tau11; 
    Psi[4] -= 2.*tau4; 
    Psi[4] -= 4.*tau5; 
    Psi[4] -= 2.*tau6; 
    Psi[4] -= 4.*tau7; 
    Psi[4] -= 4.*tau8; 
    Psi[4] -= 2.*tau9;
    
    // Psi_xy    
    Psi[5] = kappa*(std::pow(x,2) + std::pow(y,2)); 
    Psi[5] += nu*(std::pow(x,2) + std::pow(y,2)); 
    Psi[5] += sigma*(-2.*std::pow(x,2) - 2.*std::pow(y,2)); 
    Psi[5] -= 4.*tau10; 
    Psi[5] -= 2.*tau11; 
    Psi[5] -= 2.*tau4; 
    Psi[5] -= 4.*tau5; 
    Psi[5] -= 2.*tau6; 
    Psi[5] -= 4.*tau7; 
    Psi[5] -= 4.*tau8; 
    Psi[5] -= 2.*tau9;

    return std::move(Psi);
}

template<LinearFormulation form, int dim>
void Manufacturef(mfem::FiniteElementSpace* u_space, MicromorphicIsotropicMaterial& material, mfem::Vector& b)
{
    const int NE = u_space->GetNE();
    mfem::Vector N, f(dim);
    mfem::Array<int> u_vdofs;
    double weight;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u_space->GetFE(el);

        int dof = FE->GetDof();
        N.SetSize(dof);
        u_vdofs.SetSize(dim*dof);
        u_space->GetElementVDofs(el,u_vdofs);

        const mfem::IntegrationRule* int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation* Tr = u_space->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            FE->CalcShape(int_point, N);
            Tr->SetIntPoint(&int_point);
            weight = int_point.weight*Tr->Weight();

            if constexpr (dim == 2)
            {
                if constexpr (form == LinearFormulation::Mindlin)
                {
                    f = ComputeMindlinf2D(Tr, int_point, material);
                } 
                else if constexpr (form == LinearFormulation::Eringen)
                {
                    f = ComputeEringenf2D(Tr, int_point, material);
                }

                for(int k=0; k<dof; k++)
                {
                    b[u_vdofs[k]] += N[k]*f[0]*weight;
                    b[u_vdofs[k+dof]] += N[k]*f[1]*weight; 
                }
            }
            else if constexpr (dim == 3)
            {
                if constexpr (form == LinearFormulation::Mindlin)
                {
                    f = ComputeMindlinf3D(Tr, int_point, material);
                } 
                else if constexpr (form == LinearFormulation::Eringen)
                {
                    f = ComputeEringenf3D(Tr, int_point, material);
                }
                
                for(int k=0; k<dof; k++)
                {
                    b[u_vdofs[k]] += N[k]*f[0]*weight;
                    b[u_vdofs[k+dof]] += N[k]*f[1]*weight;
                    b[u_vdofs[k+2*dof]] += N[k]*f[2]*weight;
                }
            }
        }
    }
}

template void Manufacturef<LinearFormulation::Mindlin, 2>(mfem::FiniteElementSpace* u_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);

template void Manufacturef<LinearFormulation::Mindlin, 3>(mfem::FiniteElementSpace* u_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);
    
template void Manufacturef<LinearFormulation::Eringen, 2>(mfem::FiniteElementSpace* u_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);

template void Manufacturef<LinearFormulation::Eringen, 3>(mfem::FiniteElementSpace* u_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);

template<LinearFormulation form, int dim>
void ManufacturePsi(mfem::FiniteElementSpace* phi_space, MicromorphicIsotropicMaterial& material, mfem::Vector& b)
{
    const int NE = phi_space->GetNE();
    mfem::Vector N, Psi(dim*(dim+1)/2);
    mfem::Array<int> phi_vdofs;
    double weight;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = phi_space->GetFE(el);

        int dof = FE->GetDof();
        N.SetSize(dof);
        phi_vdofs.SetSize(dim*dim*dof);
        phi_space->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = phi_space->GetElementTransformation(el);

        for (int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            FE->CalcShape(int_point, N);
            Tr->SetIntPoint(&int_point);
            weight = int_point.weight*Tr->Weight();

            if constexpr (dim == 2)
            {
                if constexpr (form == LinearFormulation::Mindlin)
                {
                    Psi = ComputeMindlinPsi2D(Tr, int_point, material); // Only 3 components computed
                } 
                else if constexpr (form == LinearFormulation::Eringen)
                {
                    Psi = ComputeEringenPsi2D(Tr, int_point, material); // Only 3 components computed
                }

                for(int k=0; k<dof; k++)
                {
                    b[phi_vdofs[k]] += N[k]*Psi[0]*weight;
                    b[phi_vdofs[k+dof]] += N[k]*Psi[2]*weight;
                    b[phi_vdofs[k+2*dof]] += N[k]*Psi[2]*weight;
                    b[phi_vdofs[k+3*dof]] += N[k]*Psi[1]*weight;
                }
            }
            else if constexpr (dim == 3)
            {
                if constexpr (form == LinearFormulation::Mindlin)
                {
                    Psi = ComputeMindlinPsi3D(Tr, int_point, material); // Only 6 components computed
                } 
                else if constexpr (form == LinearFormulation::Eringen)
                {
                    Psi = ComputeEringenPsi3D(Tr, int_point, material); // Only 6 components computed
                }

                for(int k=0; k<dof;k++)
                {
                    b[phi_vdofs[k]] += N[k]*Psi[0]*weight;
                    b[phi_vdofs[k+dof]] += N[k]*Psi[5]*weight;
                    b[phi_vdofs[k+2*dof]] += N[k]*Psi[4]*weight;
                    b[phi_vdofs[k+3*dof]] += N[k]*Psi[5]*weight;
                    b[phi_vdofs[k+4*dof]] += N[k]*Psi[1]*weight;
                    b[phi_vdofs[k+5*dof]] += N[k]*Psi[3]*weight;
                    b[phi_vdofs[k+6*dof]] += N[k]*Psi[4]*weight;
                    b[phi_vdofs[k+7*dof]] += N[k]*Psi[3]*weight;
                    b[phi_vdofs[k+8*dof]] += N[k]*Psi[2]*weight;
                }
            }
        }
    }
}

template void ManufacturePsi<LinearFormulation::Mindlin, 2>(mfem::FiniteElementSpace* phi_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);
        
template void ManufacturePsi<LinearFormulation::Mindlin, 3>(mfem::FiniteElementSpace* phi_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);

template void ManufacturePsi<LinearFormulation::Eringen, 2>(mfem::FiniteElementSpace* phi_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);

template void ManufacturePsi<LinearFormulation::Eringen, 3>(mfem::FiniteElementSpace* phi_space, 
                                                            MicromorphicIsotropicMaterial& material,
                                                            mfem::Vector& b);

template<NonlinearFormulation form>
mfem::Vector GetIPMicromorphicIsotropicBLMResidual(mfem::ElementTransformation* Tr, 
                                                    const mfem::IntegrationPoint& int_point, 
                                                    Material& material)
{
    mfem::Vector ipc(2), ip_BLM_res(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    
    double lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
    double mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
    double eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
    double nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
    double kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
    double tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
    double sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);

    // R_x component 
    ip_BLM_res[0] = 3.*x*(lambda + tau)*(27.*std::pow(x,4) + 18.*std::pow(x,2) + 9.*std::pow(y,4) 
                        + 6.*std::pow(y,2) + 2.);
    ip_BLM_res[0] += 6.*x*(mu + sigma)*(27.*std::pow(x,4) + 18.*std::pow(x,2) + 2.);

    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BLM_res[0] += 2.*eta*x*(27.*std::pow(x,4) + 30.*std::pow(x,2) + 9.*std::pow(y,4) 
                            + 12.*std::pow(y,2) + 4.);
        ip_BLM_res[0] += 2.*kappa*(27.*std::pow(x,5) + 9.*std::pow(x,4)*y + 30.*std::pow(x,3) 
                            + 18.*std::pow(x,2)*std::pow(y,3) + 6.*std::pow(x,2)*y +
                            4.*x + 6.*std::pow(y,3) + y);
        ip_BLM_res[0] += 2.*nu*(27.*std::pow(x,5) + 9.*std::pow(x,4)*y + 30.*std::pow(x,3) +
                            6.*std::pow(x,2)*y + 4.*x + y);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BLM_res[0] += 4.*eta*x*(27.*std::pow(x, 4) + 12.*std::pow(x, 2) + 9.*std::pow(y, 4) + 3.*std::pow(y, 2) + 1.);
        ip_BLM_res[0] += -2.*kappa*(3.*std::pow(x, 2) + 1.)*(-18.*std::pow(x, 3) 
                                    + 3.*std::pow(x, 2)*y - 2.*x + 6.*std::pow(y, 3) + y);
        ip_BLM_res[0] += 2.*nu*(3.*std::pow(x, 2) + 1.)*(18.*std::pow(x, 3) - 3.*std::pow(x, 2)*y + 2.*x - y);
    }

    // R_y component 
    ip_BLM_res[1] = 3.*y*(lambda + tau)*(9.*std::pow(x,4) + 6.*std::pow(x,2) + 27.*std::pow(y,4) 
                        + 18.*std::pow(y,2) + 2.);
    ip_BLM_res[1] += 6.*y*(mu + sigma)*(27.*std::pow(y,4) + 18.*std::pow(y,2) + 2.);

    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BLM_res[1] += 2.*eta*y*(9.*std::pow(x,4) + 12.*std::pow(x,2) + 27.*std::pow(y,4) 
                            + 30.*std::pow(y,2) + 4.);
        ip_BLM_res[1] += 2.*kappa*(18.*std::pow(x,3)*std::pow(y,2) + 6.*std::pow(x,3) + 
                            9.*x*std::pow(y,4) + 6.*x*std::pow(y,2) + x +27.*std::pow(y,5)
                            + 30.*std::pow(y,3) + 4.*y);
        ip_BLM_res[1] += 2.*nu*(9.*x*std::pow(y,4) + 6.*x*std::pow(y,2) + x + 27.*std::pow(y,5) 
                            + 30.*std::pow(y,3) + 4.*y);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BLM_res[1] += 4.*eta*y*(9.*std::pow(x, 4) + 3.*std::pow(x, 2) + 27.*std::pow(y, 4) + 12.*std::pow(y, 2) + 1.);
        ip_BLM_res[1] += -2.*kappa*(3.*std::pow(y, 2) + 1.)*(6.*std::pow(x, 3) 
                                    + 3.*x*std::pow(y, 2) + x - 18.*std::pow(y, 3) - 2.*y);
        ip_BLM_res[1] += -2.*nu*(3.*std::pow(y, 2) + 1.)*(3.*x*std::pow(y, 2) + x - 18.*std::pow(y, 3) - 2.*y);
    }

    return std::move(ip_BLM_res);
}

template mfem::Vector GetIPMicromorphicIsotropicBLMResidual<NonlinearFormulation::Eringen>(mfem::ElementTransformation* Tr, 
                                                            const mfem::IntegrationPoint& int_point, Material& material);
    
template mfem::Vector GetIPMicromorphicIsotropicBLMResidual<NonlinearFormulation::Physical>(mfem::ElementTransformation* Tr, 
                                                            const mfem::IntegrationPoint& int_point, Material& material);

template<NonlinearFormulation form>
mfem::Vector GetIPMicromorphicFungBLMResidual(mfem::ElementTransformation* Tr, 
                                                const mfem::IntegrationPoint& int_point, 
                                                Material& material)
{
    mfem::Vector ipc(2), ip_BLM_res(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    
    double a = material.GetMatProp("a")->Eval(*Tr, int_point);
    double A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
    double A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
    double A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
    double A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
    double A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
    double A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);
    double eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
    double nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
    double kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
    double tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
    double sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);

    // R_x component
    ip_BLM_res[0] = A1*A1 * ( 729.*std::pow(x,13) +1458.*std::pow(x,11) + 1053.*std::pow(x,9) 
                        + 324.*std::pow(x,7) + 36.*std::pow(x,5) );
    ip_BLM_res[0] += A1*A3 * ( 1458.*std::pow(x,9)*std::pow(y,4) + 972.*std::pow(x,9)*std::pow(y,2)
                        + 1944.*std::pow(x,7)*std::pow(y,4) + 1296.*std::pow(x,7)*std::pow(y,2) 
                        + 810.*std::pow(x,5)*std::pow(y,4) + 540.*std::pow(x,5)*std::pow(y,2) 
                        + 108.*std::pow(x,3)*std::pow(y,4) + 72.*std::pow(x,3)*std::pow(y,2) );
    ip_BLM_res[0] += A1 * ( 27.*std::pow(x,5) + 18.*std::pow(x,3) + 2.*x );
    ip_BLM_res[0] += A2*A5 * ( 729.*std::pow(x,6)*std::pow(y,7) + 729.*std::pow(x,6)*std::pow(y,5) 
                        + 162.*std::pow(x,6)*std::pow(y,3) + 729.*std::pow(x,4)*std::pow(y,7) 
                        + 729.*std::pow(x,4)*std::pow(y,5) + 162.*std::pow(x,4)*std::pow(y,3) 
                        + 162.*std::pow(x,2)*std::pow(y,7) + 162.*std::pow(x,2)*std::pow(y,5)
                        + 36.*std::pow(x,2)*std::pow(y,3) );
    ip_BLM_res[0] += A2*A6 * ( 729.*std::pow(x,2)*std::pow(y,11) + 1215.*std::pow(x,2)*std::pow(y,9) 
                        + 648.*std::pow(x,2)*std::pow(y,7) + 108.*std::pow(x,2)*std::pow(y,5)
                        + 243.*std::pow(y,11) + 405.*std::pow(y,9) + 216.*std::pow(y,7) + 36.*std::pow(y,5) );
    ip_BLM_res[0] += A3*A3 * ( 729.*std::pow(x,5)*std::pow(y,8) + 972.*std::pow(x,5)*std::pow(y,6)
                        + 324.*std::pow(x,5)*std::pow(y,4) + 486.*std::pow(x,3)*std::pow(y,8)
                        + 648.*std::pow(x,3)*std::pow(y,6) + 216.*std::pow(x,3)*std::pow(y,4)
                        + 81.*x*std::pow(y,8) + 108.*x*std::pow(y,6) + 36.*x*std::pow(y,4) );
    ip_BLM_res[0] += A3*A5 * ( 729.*std::pow(x,10)*std::pow(y,3) + 243.*std::pow(x,10)*y 
                        + 1215.*std::pow(x,8)*std::pow(y,3) + 405.*std::pow(x,8)*y 
                        + 648.*std::pow(x,6)*std::pow(y,3) + 216.*std::pow(x,6)*y 
                        + 108.*std::pow(x,4)*std::pow(y,3) + 36.*std::pow(x,4)*y );
    ip_BLM_res[0] += A3*A6 * ( 729.*std::pow(x,6)*std::pow(y,7) + 729.*std::pow(x,6)*std::pow(y,5) 
                        + 162.*std::pow(x,6)*std::pow(y,3) + 729.*std::pow(x,4)*std::pow(y,7) 
                        + 729.*std::pow(x,4)*std::pow(y,5) + 162.*std::pow(x,4)*std::pow(y,3) 
                        + 162.*std::pow(x,2)*std::pow(y,7) + 162.*std::pow(x,2)*std::pow(y,5) 
                        + 36.*std::pow(x,2)*std::pow(y,3) );
    ip_BLM_res[0] += A3 * ( 9.*x*std::pow(y,4) + 6.*x*std::pow(y,2) );
    ip_BLM_res[0] += A6 * ( 18.*std::pow(x,2)*std::pow(y,3) + 6.*std::pow(x,2)*y 
                        + 6.*std::pow(y,3) + 2.*y );
    ip_BLM_res[0] *= 3.* a * std::exp( 81.*A1*std::pow(x,8)/4. + 27.*A1*std::pow(x,6) + 9.*A1*std::pow(x,4) 
                        + 81.*A2*std::pow(y,8)/4. + 27.*A2*std::pow(y,6) + 9.*A2*std::pow(y,4) 
                        + 81.*A3*std::pow(x,4)*std::pow(y,4)/2. + 27.*A3*std::pow(x,4)*std::pow(y,2) 
                        + 27.*A3*std::pow(x,2)*std::pow(y,4) + 18.*A3*std::pow(x,2)*std::pow(y,2) );
    ip_BLM_res[0] += 3.*x*tau*(27.*std::pow(x,4) + 18.*std::pow(x,2) + 9.*std::pow(y,4) 
                        + 6.*std::pow(y,2) + 2.);
    ip_BLM_res[0] += 6.*x*sigma*(27.*std::pow(x,4) + 18.*std::pow(x,2) + 2.);
    
    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BLM_res[0] += 2.*eta*x*(27.*std::pow(x,4) + 30.*std::pow(x,2) + 9.*std::pow(y,4) 
                            + 12.*std::pow(y,2) + 4.);
        ip_BLM_res[0] += 2.*kappa*(27.*std::pow(x,5) + 9.*std::pow(x,4)*y + 30.*std::pow(x,3) 
                            + 18.*std::pow(x,2)*std::pow(y,3) + 6.*std::pow(x,2)*y +
                            4.*x + 6.*std::pow(y,3) + y);
        ip_BLM_res[0] += 2.*nu*(27.*std::pow(x,5) + 9.*std::pow(x,4)*y + 30.*std::pow(x,3) +
                            6.*std::pow(x,2)*y + 4.*x + y);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BLM_res[0] += 4.*eta*x*(27.*std::pow(x, 4) + 12.*std::pow(x, 2) + 9.*std::pow(y, 4) + 3.*std::pow(y, 2) + 1.);
        ip_BLM_res[0] += -2.*kappa*(3.*std::pow(x, 2) + 1.)*(-18.*std::pow(x, 3) 
                                    + 3.*std::pow(x, 2)*y - 2.*x + 6.*std::pow(y, 3) + y);
        ip_BLM_res[0] += 2.*nu*(3.*std::pow(x, 2) + 1.)*(18.*std::pow(x, 3) - 3.*std::pow(x, 2)*y + 2.*x - y);
    }

    // R_y component 
    ip_BLM_res[1] = A1*A5 * ( 729.*std::pow(x,11)*std::pow(y,2) + 243.*std::pow(x,11) 
                        + 1215.*std::pow(x,9)*std::pow(y,2) + 405.*std::pow(x,9) 
                        + 648.*std::pow(x,7)*std::pow(y,2) + 216.*std::pow(x,7) 
                        + 108.*std::pow(x,5)*std::pow(y,2) + 36.*std::pow(x,5) );
    ip_BLM_res[1] += A1*A6 * ( 729.*std::pow(x,7)*std::pow(y,6) + 729.*std::pow(x,7)*std::pow(y,4) 
                        + 162.*std::pow(x,7)*std::pow(y,2) + 729.*std::pow(x,5)*std::pow(y,6) 
                        + 729.*std::pow(x,5)*std::pow(y,4) + 162.*std::pow(x,5)*std::pow(y,2) 
                        + 162.*std::pow(x,3)*std::pow(y,6) + 162.*std::pow(x,3)*std::pow(y,4) 
                        + 36.*std::pow(x,3)*std::pow(y,2) );
    ip_BLM_res[1] += A2*A2 * ( 729.*std::pow(y,13) + 1458.*std::pow(y,11) + 1053.*std::pow(y,9) 
                        + 324.*std::pow(y,7) + 36.*std::pow(y,5) );
    ip_BLM_res[1] += A2*A3 * ( 1458.*std::pow(x,4)*std::pow(y,9) + 1944.*std::pow(x,4)*std::pow(y,7) 
                        + 810.*std::pow(x,4)*std::pow(y,5) + 108.*std::pow(x,4)*std::pow(y,3) 
                        + 972.*std::pow(x,2)*std::pow(y,9) + 1296.*std::pow(x,2)*std::pow(y,7) 
                        + 540.*std::pow(x,2)*std::pow(y,5) + 72.*std::pow(x,2)*std::pow(y,3) );
    ip_BLM_res[1] += A2 * ( 27.*std::pow(y,5) + 18.*std::pow(y,3) + 2.*y );
    ip_BLM_res[1] += A3*A3 * ( 729.*std::pow(x,8)*std::pow(y,5) + 486.*std::pow(x,8)*std::pow(y,3) 
                        + 81.*std::pow(x,8)*y + 972.*std::pow(x,6)*std::pow(y,5) 
                        + 648.*std::pow(x,6)*std::pow(y,3) + 108.*std::pow(x,6)*y 
                        + 324.*std::pow(x,4)*std::pow(y,5) + 216.*std::pow(x,4)*std::pow(y,3) 
                        + 36.*std::pow(x,4)*y );
    ip_BLM_res[1] += A3*A5 * ( 729.*std::pow(x,7)*std::pow(y,6) + 729.*std::pow(x,7)*std::pow(y,4) 
                        + 162.*std::pow(x,7)*std::pow(y,2) + 729.*std::pow(x,5)*std::pow(y,6) 
                        + 729.*std::pow(x,5)*std::pow(y,4) + 162.*std::pow(x,5)*std::pow(y,2) 
                        + 162.*std::pow(x,3)*std::pow(y,6) + 162.*std::pow(x,3)*std::pow(y,4) 
                        + 36.*std::pow(x,3)*std::pow(y,2) );
    ip_BLM_res[1] += A3*A6 * (729.*std::pow(x,3)*std::pow(y,10) + 1215.*std::pow(x,3)*std::pow(y,8) 
                        + 648.*std::pow(x,3)*std::pow(y,6) + 108.*std::pow(x,3)*std::pow(y,4) 
                        + 243.*x*std::pow(y,10) + 405.*x*std::pow(y,8) 
                        + 216.*x*std::pow(y,6) + 36.*x*std::pow(y,4) );
    ip_BLM_res[1] += A3 * ( 9.*std::pow(x,4)*y + 6.*std::pow(x,2)*y );
    ip_BLM_res[1] += A5 * ( 18.*std::pow(x,3)*std::pow(y,2) + 6.*std::pow(x,3) 
                        + 6.*x*std::pow(y,2) + 2.*x );
    ip_BLM_res[1] *= 3. * a * std::exp( 81.*A1*std::pow(x,8)/4. + 27.*A1*std::pow(x,6) + 9.*A1*std::pow(x,4) 
                        + 81.*A2*std::pow(y,8)/4. + 27.*A2*std::pow(y,6) + 9.*A2*std::pow(y,4) 
                        + 81.*A3*std::pow(x,4)*std::pow(y,4)/2. + 27.*A3*std::pow(x,4)*std::pow(y,2) 
                        + 27.*A3*std::pow(x,2)*std::pow(y,4) + 18.*A3*std::pow(x,2)*std::pow(y,2) );
    ip_BLM_res[1] += 3.*y*tau*(9.*std::pow(x,4) + 6.*std::pow(x,2) + 27.*std::pow(y,4) 
                    + 18.*std::pow(y,2) + 2.);
    ip_BLM_res[1] += 6.*y*sigma*(27.*std::pow(y,4) + 18.*std::pow(y,2) + 2.);

    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BLM_res[1] += 2.*eta*y*(9.*std::pow(x,4) + 12.*std::pow(x,2) + 27.*std::pow(y,4) 
                            + 30.*std::pow(y,2) + 4.);
        ip_BLM_res[1] += 2.*kappa*(18.*std::pow(x,3)*std::pow(y,2) + 6.*std::pow(x,3) + 
                            9.*x*std::pow(y,4) + 6.*x*std::pow(y,2) + x +27.*std::pow(y,5)
                            + 30.*std::pow(y,3) + 4.*y);
        ip_BLM_res[1] += 2.*nu*(9.*x*std::pow(y,4) + 6.*x*std::pow(y,2) + x + 27.*std::pow(y,5) 
                            + 30.*std::pow(y,3) + 4.*y);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BLM_res[1] += 4.*eta*y*(9.*std::pow(x, 4) + 3.*std::pow(x, 2) + 27.*std::pow(y, 4) + 12.*std::pow(y, 2) + 1.);
        ip_BLM_res[1] += -2.*kappa*(3.*std::pow(y, 2) + 1.)*(6.*std::pow(x, 3) 
                                    + 3.*x*std::pow(y, 2) + x - 18.*std::pow(y, 3) - 2.*y);
        ip_BLM_res[1] += -2.*nu*(3.*std::pow(y, 2) + 1.)*(3.*x*std::pow(y, 2) + x - 18.*std::pow(y, 3) - 2.*y);
    }

    return std::move(ip_BLM_res);
}

template mfem::Vector GetIPMicromorphicFungBLMResidual<NonlinearFormulation::Eringen>(mfem::ElementTransformation* Tr, 
                                                        const mfem::IntegrationPoint& int_point, Material& material);
                                                        
template mfem::Vector GetIPMicromorphicFungBLMResidual<NonlinearFormulation::Physical>(mfem::ElementTransformation* Tr, 
                                                        const mfem::IntegrationPoint& int_point, Material& material);

template<NonlinearFormulation form, MaterialDescription descr>
void ManufactureMicromorphicBLMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                        Material& material, mfem::Vector& BLM_residual)
{
    const int NE = fespaces[0]->GetNE();
    const int dim = fespaces[0]->GetMesh()->SpaceDimension();
    mfem::Vector N, ip_res(dim);
    mfem::Array<int> u_vdofs;
    double weight;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *el_u = fespaces[0]->GetFE(el);
        const mfem::FiniteElement *el_phi = fespaces[1]->GetFE(el);

        int dof = el_u->GetDof();
        N.SetSize(dof);
        u_vdofs.SetSize(dim*dof);
        fespaces[0]->GetElementVDofs(el,u_vdofs);

        int order = (el_u->GetOrder() >= el_phi->GetOrder()) ? el_u->GetOrder() : el_phi->GetOrder();
        const mfem::IntegrationRule* int_rule = &mfem::IntRules.Get(el_u->GetGeomType(), 3*order);
        mfem::ElementTransformation* Tr = fespaces[0]->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            el_u->CalcShape(int_point, N);
            Tr->SetIntPoint(&int_point);
            weight = int_point.weight*Tr->Weight();

            if constexpr (descr == MaterialDescription::MicromorphicIsotropic)
            {
                if constexpr (form == NonlinearFormulation::Eringen)
                {
                    ip_res = GetIPMicromorphicIsotropicBLMResidual<NonlinearFormulation::Eringen>(Tr, int_point, material);
                }
                else if constexpr (form == NonlinearFormulation::Physical)
                {
                    ip_res = GetIPMicromorphicIsotropicBLMResidual<NonlinearFormulation::Physical>(Tr, int_point, material);
                }
            }
            else if constexpr (descr == MaterialDescription::MicromorphicFung)
            {
                if constexpr (form == NonlinearFormulation::Eringen)
                {
                    ip_res = GetIPMicromorphicFungBLMResidual<NonlinearFormulation::Eringen>(Tr, int_point, material);
                }
                else if constexpr (form == NonlinearFormulation::Physical)
                {
                    ip_res = GetIPMicromorphicFungBLMResidual<NonlinearFormulation::Physical>(Tr, int_point, material);
                }
            }

            for (int i=0; i<dof; i++)
            {
                BLM_residual[u_vdofs[i]] -= N[i]*ip_res[0]*weight;
                BLM_residual[u_vdofs[i+dof]] -= N[i]*ip_res[1]*weight;
            }
        }
    }
}

template void ManufactureMicromorphicBLMResidual<NonlinearFormulation::Eringen, MaterialDescription::MicromorphicIsotropic>
                                                (const mfem::Array<mfem::FiniteElementSpace*> fespaces, Material& material, 
                                                mfem::Vector& BLM_residual);

template void ManufactureMicromorphicBLMResidual<NonlinearFormulation::Physical, MaterialDescription::MicromorphicIsotropic>
                                                (const mfem::Array<mfem::FiniteElementSpace*> fespaces, Material& material, 
                                                mfem::Vector& BLM_residual);

template void ManufactureMicromorphicBLMResidual<NonlinearFormulation::Eringen, MaterialDescription::MicromorphicFung>
                                                (const mfem::Array<mfem::FiniteElementSpace*> fespaces, Material& material, 
                                                mfem::Vector& BLM_residual);

template void ManufactureMicromorphicBLMResidual<NonlinearFormulation::Physical, MaterialDescription::MicromorphicFung>
                                                (const mfem::Array<mfem::FiniteElementSpace*> fespaces, Material& material, 
                                                mfem::Vector& BLM_residual);

template<NonlinearFormulation form>
mfem::Vector GetIPMicromorphicIsotropicBAMResidual(mfem::ElementTransformation* Tr, 
                                                    const mfem::IntegrationPoint& int_point,
                                                    Material& material)
{
    mfem::Vector ipc(2), ip_BAM_res(4);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    
    double eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
    double nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
    double kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
    double tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
    double sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);
    double tau1 = material.GetMatProp("tau1")->Eval(*Tr, int_point);
    double tau2 = material.GetMatProp("tau2")->Eval(*Tr, int_point);
    double tau3 = material.GetMatProp("tau3")->Eval(*Tr, int_point);
    double tau4 = material.GetMatProp("tau4")->Eval(*Tr, int_point);
    double tau5 = material.GetMatProp("tau5")->Eval(*Tr, int_point);
    double tau6 = material.GetMatProp("tau6")->Eval(*Tr, int_point);
    double tau7 = material.GetMatProp("tau7")->Eval(*Tr, int_point);
    double tau8 = material.GetMatProp("tau8")->Eval(*Tr, int_point);
    double tau9 = material.GetMatProp("tau9")->Eval(*Tr, int_point);
    double tau10 = material.GetMatProp("tau10")->Eval(*Tr, int_point);
    double tau11 = material.GetMatProp("tau11")->Eval(*Tr, int_point);
    
    // R_xx component 
    ip_BAM_res[0] = 2.*tau1*(3.*std::pow(x,2) + 1.)*(42.*std::pow(x,4) + 30.*std::pow(x,3)*y 
                        + 9.*std::pow(x,2)*std::pow(y,2) + 37.*std::pow(x,2) + 22.*x*y + 9.*std::pow(y,2) + 3.);
    ip_BAM_res[0] += 2.*tau2*(126.*std::pow(x,6) + 27.*std::pow(x,4)*std::pow(y,2) + 153.*std::pow(x,4) 
                        + 72.*std::pow(x,3)*std::pow(y,3) + 24.*std::pow(x,3)*y + 36.*std::pow(x,2)*std::pow(y,2) 
                        + 46.*std::pow(x,2) + 18.*x*std::pow(y,5) + 36.*x*std::pow(y,3) + 10.*x*y 
                        + 9.*std::pow(y,2) + 3.);
    ip_BAM_res[0] += 2.*tau3*(3.*std::pow(x,2) + 1.)*(21.*std::pow(x,4) + 9.*std::pow(x,2)*std::pow(y,2)
                        + 19.*std::pow(x,2) + 9.*std::pow(y,2) + 2.);
    ip_BAM_res[0] +=  2.*tau4*(3.*std::pow(x,2) + 1.)*(24.*std::pow(x,4) + 24.*std::pow(x,3)*y 
                        + 9.*std::pow(x,2)*std::pow(y,2) + 19.*std::pow(x,2) + 16.*x*y + 3.*std::pow(y,2) + 1.);
    ip_BAM_res[0] += 4.*tau5*(63.*std::pow(x,6) + 36.*std::pow(x,5)*y + 36.*std::pow(x,4)*std::pow(y,2)
                        + 84.*std::pow(x,4) + 36.*std::pow(x,3)*std::pow(y,3) + 48.*std::pow(x,3)*y 
                        + 36.*std::pow(x,2)*std::pow(y,4) + 18.*std::pow(x,2)*std::pow(y,2) + 23.*std::pow(x,2)
                        + 9.*x*std::pow(y,5) + 18.*x*std::pow(y,3) + 13.*x*y + 9.*std::pow(y,4) 
                        + 2.*std::pow(y,2) + 1.);
    ip_BAM_res[0] += 2.*tau6*(126.*std::pow(x,6) + 45.*std::pow(x,4)*std::pow(y,2) + 105.*std::pow(x,4)
                        + 72.*std::pow(x,3)*std::pow(y,3) + 24.*std::pow(x,3)*y + 18.*std::pow(x,2)*std::pow(y,2) 
                        + 24.*std::pow(x,2) + 18.*x*std::pow(y,5) + 36.*x*std::pow(y,3) + 10.*x*y + std::pow(y,2) + 1.);
    ip_BAM_res[0] += 2.*tau7*(3.*std::pow(x,2) + 1.)*(45.*std::pow(x,4) + 24.*std::pow(x,2)*std::pow(y,2)
                        + 22.*std::pow(x,2) + 4.*std::pow(y,2) + 1.);
    ip_BAM_res[0] += 4.*tau8*(63.*std::pow(x,6) + 9.*std::pow(x,5)*y + 36.*std::pow(x,4)*std::pow(y,2) 
                        + 84.*std::pow(x,4) + 12.*std::pow(x,3)*y + 36.*std::pow(x,2)*std::pow(y,4)
                        + 18.*std::pow(x,2)*std::pow(y,2) + 23.*std::pow(x,2) + 3.*x*y + 9.*std::pow(y,4)
                        + 2.*std::pow(y,2) + 1.);
    ip_BAM_res[0] += 2.*tau9*(3.*std::pow(x,2) + 1.)*(24.*std::pow(x,4) + 9.*std::pow(x,2)*std::pow(y,2) 
                        + 19.*std::pow(x,2) + 3.*std::pow(y,2) + 1.);
    ip_BAM_res[0] += 2.*tau10*(63.*std::pow(x,6) + 72.*std::pow(x,4)*std::pow(y,2) + 93.*std::pow(x,4)
                        + 72.*std::pow(x,2)*std::pow(y,4) + 36.*std::pow(x,2)*std::pow(y,2) + 25.*std::pow(x,2) 
                        + 18.*std::pow(y,4) + 4.*std::pow(y,2) + 1.);
    ip_BAM_res[0] += 2.*tau11*(3.*std::pow(x,2) + 1.)*(42.*std::pow(x,4) + 6.*std::pow(x,3)*y
                        + 15.*std::pow(x,2)*std::pow(y,2) + 21.*std::pow(x,2) + 6.*x*y + std::pow(y,2) + 1.);
    
    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BAM_res[0] -= 3.*tau*std::pow(3.*std::pow(x,2) + 1., 2)*(3.*std::pow(x,4) + 2.*std::pow(x,2) 
                            + 3.*std::pow(y,4) + 2.*std::pow(y,2)) / 2.;
        ip_BAM_res[0] -= 3.*sigma*std::pow(x,2)*std::pow(3.*std::pow(x,2) + 1., 2)*(3.*std::pow(x,2) + 2.);
        ip_BAM_res[0] -= (eta-tau)*std::pow(3.*std::pow(x,2) + 1., 2)*(3.*std::pow(x,4) + 4.*std::pow(x,2) 
                            + 3.*std::pow(y,4) + 4.*std::pow(y,2));
        ip_BAM_res[0] -= (nu-sigma)*std::pow(x,2)*std::pow(3.*std::pow(x,2) + 1., 2)*(3.*std::pow(x,2) + 4.);
        ip_BAM_res[0] -= (kappa-sigma)*std::pow(x,2)*std::pow(3.*std::pow(x,2) + 1., 2)*(3.*std::pow(x,2) + 4.);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BAM_res[0] += 3.*tau*std::pow(3.*std::pow(x, 2) + 1., 2)*(3.*std::pow(x, 4) 
                                + 2.*std::pow(x, 2) + 3.*std::pow(y, 4) + 2.*std::pow(y, 2))/2.;
        ip_BAM_res[0] += 3.*sigma*std::pow(x, 2)*std::pow(3.*std::pow(x, 2) + 1., 2)*(3.*std::pow(x, 2) + 2.);
        ip_BAM_res[0] += 2.*(eta - tau)*std::pow(3.*std::pow(x, 2) + 1., 2)*(3.*std::pow(x, 4) 
                                            + std::pow(x, 2) + 3.*std::pow(y, 4) + std::pow(y, 2));
        ip_BAM_res[0] += 2.*std::pow(x, 2)*(kappa - sigma)*std::pow(3.*std::pow(x, 2) + 1., 3);
        ip_BAM_res[0] += 2.*std::pow(x, 2)*(nu - sigma)*std::pow(3.*std::pow(x, 2) + 1., 3);
    }

    // R_xy component
    ip_BAM_res[1] = 2.*tau1*(3.*std::pow(x,2) + 1.)*(42.*std::pow(x,4) + 30.*std::pow(x,3)*y 
                    + 39.*std::pow(x,2)*std::pow(y,2) + 7.*std::pow(x,2) + 24.*x*std::pow(y,3) + 6.*x*y 
                    + 15.*std::pow(y,4) + 5.*std::pow(y,2));
    ip_BAM_res[1] += 2.*tau2*(126.*std::pow(x,6) + 18.*std::pow(x,5)*y + 117.*std::pow(x,4)*std::pow(y,2) 
                    + 63.*std::pow(x,4) + 36.*std::pow(x,3)*std::pow(y,3) + 24.*std::pow(x,3)*y 
                    + 45.*std::pow(x,2)*std::pow(y,4) + 54.*std::pow(x,2)*std::pow(y,2) + 7.*std::pow(x,2) 
                    + 36.*x*std::pow(y,5) + 36.*x*std::pow(y,3) + 10.*x*y + 15.*std::pow(y,4) + 5.*std::pow(y,2));
    ip_BAM_res[1] += 2.*tau3*(3.*std::pow(x,2) + 1.)*(21.*std::pow(x,4) + 24.*std::pow(x,2)*std::pow(y,2)
                    + 4.*std::pow(x,2) + 15.*std::pow(y,4) + 4.*std::pow(y,2));
    ip_BAM_res[1] += 2.*tau4*(3.*std::pow(x,2) + 1.)*(21.*std::pow(x,4) + 24.*std::pow(x,3)*y 
                    + 24.*std::pow(x,2)*std::pow(y,2) + 6.*std::pow(x,2) + 12.*x*std::pow(y,3) + 4.*x*y
                    + 4.*std::pow(y,2) + 1.);
    ip_BAM_res[1] += 4.*tau5*(63.*std::pow(x,6) + 36.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2)
                    + 30.*std::pow(x,4) + 36.*std::pow(x,3)*std::pow(y,3) + 24.*std::pow(x,3)*y 
                    + 36.*std::pow(x,2)*std::pow(y,4) + 54.*std::pow(x,2)*std::pow(y,2) + 9.*std::pow(x,2)
                    + 18.*x*std::pow(y,5) + 24.*x*std::pow(y,3) + 6.*x*y + 9.*std::pow(y,4) + 9.*std::pow(y,2) + 1.);
    ip_BAM_res[1] += 2.*tau6*(63.*std::pow(x,6) + 90.*std::pow(x,4)*std::pow(y,2) + 75.*std::pow(x,4) 
                    + 36.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y + 36.*std::pow(x,2)*std::pow(y,2) 
                    + 21.*std::pow(x,2) + 36.*x*std::pow(y,5) + 36.*x*std::pow(y,3) + 8.*x*y + 2.*std::pow(y,2) + 1.);
    ip_BAM_res[1] += 2.*tau7*(3.*std::pow(x,2) + 1.)*(21.*std::pow(x,4) + 39.*std::pow(x,2)*std::pow(y,2) 
                    + 21.*std::pow(x,2) + 5.*std::pow(y,2) + 2.);
    ip_BAM_res[1] += 4.*tau8*(63.*std::pow(x,6) + 18.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2) 
                    + 30.*std::pow(x,4) + 18.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y 
                    + 36.*std::pow(x,2)*std::pow(y,4) + 54.*std::pow(x,2)*std::pow(y,2) + 9.*std::pow(x,2)
                    + 6.*x*std::pow(y,3) + 2.*x*y + 9.*std::pow(y,4) + 9.*std::pow(y,2) + 1.);
    ip_BAM_res[1] += 2.*tau9*(3.*std::pow(x,2) + 1.)*(21.*std::pow(x,4) + 6.*std::pow(x,3)*y
                    + 24.*std::pow(x,2)*std::pow(y,2) + 6.*std::pow(x,2) + 2.*x*y + 4.*std::pow(y,2) + 1.);
    ip_BAM_res[1] += 2.*tau10*(63.*std::pow(x,6) + 45.*std::pow(x,4)*std::pow(y,2)+ 30.*std::pow(x,4)
                    + 72.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2) + 15.*std::pow(x,2)
                    + 18.*std::pow(y,4) + 17.*std::pow(y,2) + 2.);
    ip_BAM_res[1] += 2.*tau11*(3.*std::pow(x,2) + 1.)*(21.*std::pow(x,4) + 6.*std::pow(x,3)*y 
                    + 30.*std::pow(x,2)*std::pow(y,2) + 18.*std::pow(x,2) + 12.*x*std::pow(y,3)+ 2.*x*y 
                    + 2.*std::pow(y,2) + 1.);

    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BAM_res[1] -= (nu-sigma)*(std::pow(x,2) + std::pow(y,2))*(3.*std::pow(x,2) + 1.) 
                        *std::pow((3.*std::pow(y,2) + 1.), 2);
        ip_BAM_res[1] -= (kappa-sigma)*(std::pow(x,2) + std::pow(y,2))*std::pow((3.*std::pow(x,2) + 1.), 2) 
                        *(3.*std::pow(y,2) + 1.);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BAM_res[1] += -(kappa - sigma)*(std::pow(x, 2) + std::pow(y, 2))*(3.*std::pow(x, 2) + 1.)
                                        *std::pow(3.*std::pow(y, 2) + 1., 2);
        ip_BAM_res[1] += -(nu - sigma)*(std::pow(x, 2) + std::pow(y, 2))*std::pow(3.*std::pow(x, 2) + 1., 2)
                                        *(3.*std::pow(y, 2) + 1.);
    }

    // R_yx component 
    ip_BAM_res[2] = 2.*tau1*(3.*std::pow(y,2) + 1.)*(15.*std::pow(x,4) + 24.*std::pow(x,3)*y 
                        + 39.*std::pow(x,2)*std::pow(y,2) + 5.*std::pow(x,2) + 30.*x*std::pow(y,3) + 6.*x*y 
                        + 42.*std::pow(y,4) + 7.*std::pow(y,2));
    ip_BAM_res[2] += 2.*tau2*(36.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2) + 15.*std::pow(x,4) 
                        + 36.*std::pow(x,3)*std::pow(y,3) + 36.*std::pow(x,3)*y + 117.*std::pow(x,2)*std::pow(y,4) 
                        + 54.*std::pow(x,2)*std::pow(y,2) + 5.*std::pow(x,2) + 18.*x*std::pow(y,5) + 24.*x*std::pow(y,3) 
                        + 10.*x*y + 126.*std::pow(y,6) + 63.*std::pow(y,4) + 7.*std::pow(y,2));
    ip_BAM_res[2] += 2.*tau3*(3.*std::pow(y,2) + 1.)*(15.*std::pow(x,4) + 24.*std::pow(x,2)*std::pow(y,2)
                        + 4.*std::pow(x,2) + 21.*std::pow(y,4) + 4.*std::pow(y,2));
    ip_BAM_res[2] += 2.*tau4*(3.*std::pow(y,2) + 1.)*(12.*std::pow(x,3)*y + 24.*std::pow(x,2)*std::pow(y,2) 
                        + 4.*std::pow(x,2) + 24.*x*std::pow(y,3) + 4.*x*y + 21.*std::pow(y,4) + 6.*std::pow(y,2) + 1.);
    ip_BAM_res[2] += 4.*tau5*(18.*std::pow(x,5)*y + 36.*std::pow(x,4)*std::pow(y,2) + 9.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 24.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) 
                        + 54.*std::pow(x,2)*std::pow(y,2) + 9.*std::pow(x,2) + 36.*x*std::pow(y,5) + 24.*x*std::pow(y,3) 
                        + 6.*x*y + 63.*std::pow(y,6) + 30.*std::pow(y,4) + 9.*std::pow(y,2) + 1.);
    ip_BAM_res[2] += 2.*tau6*(36.*std::pow(x,5)*y + 36.*std::pow(x,3)*std::pow(y,3) + 36.*std::pow(x,3)*y 
                        + 90.*std::pow(x,2)*std::pow(y,4) + 36.*std::pow(x,2)*std::pow(y,2) + 2.*std::pow(x,2)
                        + 12.*x*std::pow(y,3) + 8.*x*y + 63.*std::pow(y,6) + 75.*std::pow(y,4) + 21.*std::pow(y,2) + 1.);
    ip_BAM_res[2] += 2.*tau7*(3.*std::pow(y,2) + 1.)*(39.*std::pow(x,2)*std::pow(y,2) + 5.*std::pow(x,2) 
                        + 21.*std::pow(y,4) + 21.*std::pow(y,2) + 2.);
    ip_BAM_res[2] += 4.*tau8*(36.*std::pow(x,4)*std::pow(y,2) + 9.*std::pow(x,4) + 18.*std::pow(x,3)*std::pow(y,3)
                        + 6.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4)+ 54.*std::pow(x,2)*std::pow(y,2) 
                        + 9.*std::pow(x,2) + 18.*x*std::pow(y,5) + 12.*x*std::pow(y,3) + 2.*x*y + 63.*std::pow(y,6) 
                        + 30.*std::pow(y,4) + 9.*std::pow(y,2) + 1.);
    ip_BAM_res[2] += 2.*tau9*(3.*std::pow(y,2) + 1.)*(24.*std::pow(x,2)*std::pow(y,2) + 4.*std::pow(x,2) 
                        + 6.*x*std::pow(y,3) + 2.*x*y + 21.*std::pow(y,4) + 6.*std::pow(y,2) + 1.);
    ip_BAM_res[2] += 2.*tau10*(72.*std::pow(x,4)*std::pow(y,2) + 18.*std::pow(x,4) + 45.*std::pow(x,2)*std::pow(y,4)
                        + 90.*std::pow(x,2)*std::pow(y,2) + 17.*std::pow(x,2) + 63.*std::pow(y,6) + 30.*std::pow(y,4)
                        + 15.*std::pow(y,2) + 2.);
    ip_BAM_res[2] += 2.*tau11*(3.*std::pow(y,2) + 1.)*(12.*std::pow(x,3)*y + 30.*std::pow(x,2)*std::pow(y,2)
                        + 2.*std::pow(x,2) + 6.*x*std::pow(y,3) + 2.*x*y + 21.*std::pow(y,4) + 18.*std::pow(y,2) + 1.);

    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BAM_res[2] -= (nu-sigma)*(std::pow(x,2) + std::pow(y,2))*std::pow((3.*std::pow(x,2) + 1.), 2) 
                        *(3.*std::pow(y,2) + 1.);
        ip_BAM_res[2] -= (kappa-sigma)*(std::pow(x,2) + std::pow(y,2))*(3.*std::pow(x,2) + 1.) 
                        *std::pow((3.*std::pow(y,2) + 1.), 2);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BAM_res[2] += -(kappa - sigma)*(std::pow(x, 2) + std::pow(y, 2))
                            *std::pow(3.*std::pow(x, 2) + 1., 2)*(3.*std::pow(y, 2) + 1.);
        ip_BAM_res[2] += -(nu - sigma)*(std::pow(x, 2) + std::pow(y, 2))*(3.*std::pow(x, 2) + 1.)
                            *std::pow(3.*std::pow(y, 2) + 1., 2);
    }

    // R_yy component
    ip_BAM_res[3] = 2.*tau1*(3.*std::pow(y,2) + 1.)*(9.*std::pow(x,2)*std::pow(y,2) + 9.*std::pow(x,2) 
                        + 30.*x*std::pow(y,3) + 22.*x*y + 42.*std::pow(y,4) + 37.*std::pow(y,2) + 3.);
    ip_BAM_res[3] += 2.*tau2*(18.*std::pow(x,5)*y + 72.*std::pow(x,3)*std::pow(y,3) + 36.*std::pow(x,3)*y 
                        + 27.*std::pow(x,2)*std::pow(y,4) + 36.*std::pow(x,2)*std::pow(y,2) + 9.*std::pow(x,2) 
                        + 24.*x*std::pow(y,3) + 10.*x*y + 126.*std::pow(y,6) + 153.*std::pow(y,4) + 46.*std::pow(y,2) 
                        + 3.);
    ip_BAM_res[3] += 2.*tau3*(3.*std::pow(y,2) + 1.)*(9.*std::pow(x,2)*std::pow(y,2) + 9.*std::pow(x,2)
                        + 21.*std::pow(y,4) + 19.*std::pow(y,2) + 2.);
    ip_BAM_res[3] += 2.*tau4*(3.*std::pow(y,2) + 1.)*(9.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2) 
                        + 24.*x*std::pow(y,3) + 16.*x*y + 24.*std::pow(y,4) + 19.*std::pow(y,2) + 1.);
    ip_BAM_res[3] += 4.*tau5*(9.*std::pow(x,5)*y + 36.*std::pow(x,4)*std::pow(y,2) + 9.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 18.*std::pow(x,3)*y + 36.*std::pow(x,2)*std::pow(y,4) 
                        + 18.*std::pow(x,2)*std::pow(y,2) + 2.*std::pow(x,2) + 36.*x*std::pow(y,5) + 48.*x*std::pow(y,3) 
                        + 13.*x*y + 63.*std::pow(y,6) + 84.*std::pow(y,4) + 23.*std::pow(y,2) + 1.);
    ip_BAM_res[3] += 2.*tau6*(18.*std::pow(x,5)*y + 72.*std::pow(x,3)*std::pow(y,3) + 36.*std::pow(x,3)*y 
                        + 45.*std::pow(x,2)*std::pow(y,4) + 18.*std::pow(x,2)*std::pow(y,2) + std::pow(x,2)
                        + 24.*x*std::pow(y,3) + 10.*x*y + 126.*std::pow(y,6) + 105.*std::pow(y,4) + 24.*std::pow(y,2) 
                        + 1.);
    ip_BAM_res[3] += 2.*tau7*(3.*std::pow(y,2) + 1.)*(24.*std::pow(x,2)*std::pow(y,2) + 4.*std::pow(x,2) 
                        + 45.*std::pow(y,4) + 22.*std::pow(y,2) + 1.);
    ip_BAM_res[3] += 4.*tau8*(36.*std::pow(x,4)*std::pow(y,2) + 9.*std::pow(x,4) + 36.*std::pow(x,2)*std::pow(y,4)
                        + 18.*std::pow(x,2)*std::pow(y,2) + 2.*std::pow(x,2) + 9.*x*std::pow(y,5) + 12.*x*std::pow(y,3)
                        + 3.*x*y + 63.*std::pow(y,6) + 84.*std::pow(y,4) + 23.*std::pow(y,2) + 1.);
    ip_BAM_res[3] += 2.*tau9*(3.*std::pow(y,2) + 1.)*(9.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2)
                        + 24.*std::pow(y,4) + 19.*std::pow(y,2) + 1.);
    ip_BAM_res[3] += 2.*tau10*(72.*std::pow(x,4)*std::pow(y,2) + 18.*std::pow(x,4) + 72.*std::pow(x,2)*std::pow(y,4)
                        + 36.*std::pow(x,2)*std::pow(y,2) + 4.*std::pow(x,2) + 63.*std::pow(y,6) + 93.*std::pow(y,4)
                        + 25.*std::pow(y,2) + 1.);
    ip_BAM_res[3] += 2.*tau11*(3.*std::pow(y,2) + 1.)*(15.*std::pow(x,2)*std::pow(y,2) + std::pow(x,2)
                        + 6.*x*std::pow(y,3) + 6.*x*y + 42.*std::pow(y,4) + 21.*std::pow(y,2) + 1.);

    if constexpr (form == NonlinearFormulation::Eringen)
    {
        ip_BAM_res[3] -= 3.*tau*std::pow(3.*std::pow(y,2) + 1., 2) *(3.*std::pow(x,4) + 2.*std::pow(x,2) 
                        + 3.*std::pow(y,4) + 2.*std::pow(y,2)) / 2.;
        ip_BAM_res[3] -= 3.*sigma*std::pow(y,2)*std::pow(3.*std::pow(y,2) + 1., 2)*(3.*std::pow(y,2) + 2.);
        ip_BAM_res[3] -= (eta-tau)*std::pow(3.*std::pow(y,2) + 1., 2)*(3.*std::pow(x,4) + 4.*std::pow(x,2) 
                            + 3.*std::pow(y,4) + 4.*std::pow(y,2));
        ip_BAM_res[3] -= (nu-sigma)*std::pow(y,2)*std::pow(3.*std::pow(y,2) + 1., 2)*(3.*std::pow(y,2) + 4.);
        ip_BAM_res[3] -= (kappa-sigma)*std::pow(y,2)*std::pow(3.*std::pow(y,2) + 1., 2)*(3.*std::pow(y,2) + 4.);
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        ip_BAM_res[3] += 3.*tau*std::pow(3.*std::pow(y, 2) + 1., 2)*(3.*std::pow(x, 4) 
                                + 2.*std::pow(x, 2) + 3.*std::pow(y, 4) + 2.*std::pow(y, 2))/2.;
        ip_BAM_res[3] += 3.*sigma*std::pow(y, 2)*std::pow(3.*std::pow(y, 2) + 1., 2)*(3.*std::pow(y, 2) + 2.);
        ip_BAM_res[3] += 2.*(eta - tau)*std::pow(3.*std::pow(y, 2) + 1., 2)*(3.*std::pow(x, 4) 
                                        + std::pow(x, 2) + 3.*std::pow(y, 4) + std::pow(y, 2));
        ip_BAM_res[3] += 2.*std::pow(y, 2)*(kappa - sigma)*std::pow(3.*std::pow(y, 2) + 1., 3);
        ip_BAM_res[3] += 2.*std::pow(y, 2)*(nu - sigma)*std::pow(3.*std::pow(y, 2) + 1., 3);
    }

    return std::move(ip_BAM_res);
}

template mfem::Vector GetIPMicromorphicIsotropicBAMResidual<NonlinearFormulation::Eringen>(mfem::ElementTransformation* Tr, 
                                                            const mfem::IntegrationPoint& int_point, Material& material);

template mfem::Vector GetIPMicromorphicIsotropicBAMResidual<NonlinearFormulation::Physical>(mfem::ElementTransformation* Tr, 
                                                            const mfem::IntegrationPoint& int_point, Material& material);

template<NonlinearFormulation form>
void ManufactureMicromorphicBAMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                        Material& material, mfem::Vector& BAM_residual)
{
    const int NE = fespaces[1]->GetNE();
    const int dim = fespaces[1]->GetMesh()->SpaceDimension();
    mfem::Vector N, ip_res(dim*dim);
    mfem::Array<int> phi_vdofs;
    double weight;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *el_u = fespaces[0]->GetFE(el);
        const mfem::FiniteElement *el_phi = fespaces[1]->GetFE(el);
        
        int dof = el_phi->GetDof();
        N.SetSize(dof);
        phi_vdofs.SetSize(dim*dim*dof);
        fespaces[1]->GetElementVDofs(el, phi_vdofs);

        int order = (el_u->GetOrder() >= el_phi->GetOrder()) ? el_u->GetOrder() : el_phi->GetOrder();
        const mfem::IntegrationRule* int_rule = &mfem::IntRules.Get(el_phi->GetGeomType(), 3*order);
        mfem::ElementTransformation *Tr = fespaces[1]->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            el_phi->CalcShape(int_point, N);
            Tr->SetIntPoint(&int_point);
            weight = int_point.weight*Tr->Weight();

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                ip_res = GetIPMicromorphicIsotropicBAMResidual<NonlinearFormulation::Eringen>(Tr, int_point, material);
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                ip_res = GetIPMicromorphicIsotropicBAMResidual<NonlinearFormulation::Physical>(Tr, int_point, material);
            }

            for (int i=0; i<dof; i++)
            {
                BAM_residual[phi_vdofs[i]] -= N[i]*ip_res[0]*weight;
                BAM_residual[phi_vdofs[i+dof]] -= N[i]*ip_res[1]*weight;
                BAM_residual[phi_vdofs[i+2*dof]] -= N[i]*ip_res[2]*weight;
                BAM_residual[phi_vdofs[i+3*dof]] -= N[i]*ip_res[3]*weight;
            }
        }
    }
}

template void ManufactureMicromorphicBAMResidual<NonlinearFormulation::Eringen>(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                                    Material& material, mfem::Vector& BAM_residual);
        
template void ManufactureMicromorphicBAMResidual<NonlinearFormulation::Physical>(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                                    Material& material, mfem::Vector& BAM_residual);

mfem::Vector GetIPAffineIsotropicBLMResidual(mfem::ElementTransformation* Tr, 
                                                const mfem::IntegrationPoint& int_point, 
                                                Material& material)
{
    mfem::Vector ipc(2), ip_BLM_res(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];
    
    double lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
    double mu = material.GetMatProp("mu")->Eval(*Tr, int_point);

    // R_x component 
    ip_BLM_res[0] = 3.*x*lambda*(27.*std::pow(x,4) + 18.*std::pow(x,2) + 9.*std::pow(y,4) 
                        + 6.*std::pow(y,2) + 2.);
    ip_BLM_res[0] += 6.*x*mu*(27.*std::pow(x,4) + 18.*std::pow(x,2) + 2.);

    // R_y component 
    ip_BLM_res[1] = 3.*y*lambda*(9.*std::pow(x,4) + 6.*std::pow(x,2) + 27.*std::pow(y,4) 
                        + 18.*std::pow(y,2) + 2.);
    ip_BLM_res[1] += 6.*y*mu*(27.*std::pow(y,4) + 18.*std::pow(y,2) + 2.);

    return std::move(ip_BLM_res);
}

mfem::Vector GetIPAffineFungBLMResidual(mfem::ElementTransformation* Tr, 
                                        const mfem::IntegrationPoint& int_point,
                                        Material& material)
{
   mfem::Vector ipc(2), ip_BLM_res(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc[0];
    double y = ipc[1];

    double a = material.GetMatProp("a")->Eval(*Tr, int_point);
    double A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
    double A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
    double A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
    double A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
    double A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
    double A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);

    // R_x component
    ip_BLM_res[0] = A1*A1 * ( 729.*std::pow(x,13) +1458.*std::pow(x,11) + 1053.*std::pow(x,9) 
                        + 324.*std::pow(x,7) + 36.*std::pow(x,5) );
    ip_BLM_res[0] += A1*A3 * ( 1458.*std::pow(x,9)*std::pow(y,4) + 972.*std::pow(x,9)*std::pow(y,2)
                        + 1944.*std::pow(x,7)*std::pow(y,4) + 1296.*std::pow(x,7)*std::pow(y,2) 
                        + 810.*std::pow(x,5)*std::pow(y,4) + 540.*std::pow(x,5)*std::pow(y,2) 
                        + 108.*std::pow(x,3)*std::pow(y,4) + 72.*std::pow(x,3)*std::pow(y,2) );
    ip_BLM_res[0] += A1 * ( 27.*std::pow(x,5) + 18.*std::pow(x,3) + 2.*x );
    ip_BLM_res[0] += A2*A5 * ( 729.*std::pow(x,6)*std::pow(y,7) + 729.*std::pow(x,6)*std::pow(y,5) 
                        + 162.*std::pow(x,6)*std::pow(y,3) + 729.*std::pow(x,4)*std::pow(y,7) 
                        + 729.*std::pow(x,4)*std::pow(y,5) + 162.*std::pow(x,4)*std::pow(y,3) 
                        + 162.*std::pow(x,2)*std::pow(y,7) + 162.*std::pow(x,2)*std::pow(y,5)
                        + 36.*std::pow(x,2)*std::pow(y,3) );
    ip_BLM_res[0] += A2*A6 * ( 729.*std::pow(x,2)*std::pow(y,11) + 1215.*std::pow(x,2)*std::pow(y,9) 
                        + 648.*std::pow(x,2)*std::pow(y,7) + 108.*std::pow(x,2)*std::pow(y,5)
                        + 243.*std::pow(y,11) + 405.*std::pow(y,9) + 216.*std::pow(y,7) + 36.*std::pow(y,5));
    ip_BLM_res[0] += A3*A3 * ( 729.*std::pow(x,5)*std::pow(y,8) + 972.*std::pow(x,5)*std::pow(y,6)
                        + 324.*std::pow(x,5)*std::pow(y,4) + 486.*std::pow(x,3)*std::pow(y,8)
                        + 648.*std::pow(x,3)*std::pow(y,6) + 216.*std::pow(x,3)*std::pow(y,4)
                        + 81.*x*std::pow(y,8) + 108.*x*std::pow(y,6) + 36.*x*std::pow(y,4) );
    ip_BLM_res[0] += A3*A5 * ( 729.*std::pow(x,10)*std::pow(y,3) + 243.*std::pow(x,10)*y 
                        + 1215.*std::pow(x,8)*std::pow(y,3) + 405.*std::pow(x,8)*y 
                        + 648.*std::pow(x,6)*std::pow(y,3) + 216.*std::pow(x,6)*y 
                        + 108.*std::pow(x,4)*std::pow(y,3) + 36.*std::pow(x,4)*y );
    ip_BLM_res[0] += A3*A6 * ( 729.*std::pow(x,6)*std::pow(y,7) + 729.*std::pow(x,6)*std::pow(y,5) 
                        + 162.*std::pow(x,6)*std::pow(y,3) + 729.*std::pow(x,4)*std::pow(y,7) 
                        + 729.*std::pow(x,4)*std::pow(y,5) + 162.*std::pow(x,4)*std::pow(y,3) 
                        + 162.*std::pow(x,2)*std::pow(y,7) + 162.*std::pow(x,2)*std::pow(y,5) 
                        + 36.*std::pow(x,2)*std::pow(y,3) );
    ip_BLM_res[0] += A3 * ( 9.*x*std::pow(y,4) + 6.*x*std::pow(y,2) );
    ip_BLM_res[0] += A6 * ( 18.*std::pow(x,2)*std::pow(y,3) + 6.*std::pow(x,2)*y 
                        + 6.*std::pow(y,3) + 2.*y );
    ip_BLM_res[0] *= 3.* a * std::exp( 81.*A1*std::pow(x,8)/4. + 27.*A1*std::pow(x,6) + 9.*A1*std::pow(x,4) 
                        + 81.*A2*std::pow(y,8)/4. + 27.*A2*std::pow(y,6) + 9.*A2*std::pow(y,4) 
                        + 81.*A3*std::pow(x,4)*std::pow(y,4)/2. + 27.*A3*std::pow(x,4)*std::pow(y,2) 
                        + 27.*A3*std::pow(x,2)*std::pow(y,4) + 18.*A3*std::pow(x,2)*std::pow(y,2));

    // R_y component 
    ip_BLM_res[1] = A1*A5 * ( 729.*std::pow(x,11)*std::pow(y,2) + 243.*std::pow(x,11) 
                        + 1215.*std::pow(x,9)*std::pow(y,2) + 405.*std::pow(x,9) 
                        + 648.*std::pow(x,7)*std::pow(y,2) + 216.*std::pow(x,7) 
                        + 108.*std::pow(x,5)*std::pow(y,2) + 36.*std::pow(x,5) );
    ip_BLM_res[1] += A1*A6 * ( 729.*std::pow(x,7)*std::pow(y,6) + 729.*std::pow(x,7)*std::pow(y,4) 
                        + 162.*std::pow(x,7)*std::pow(y,2) + 729.*std::pow(x,5)*std::pow(y,6) 
                        + 729.*std::pow(x,5)*std::pow(y,4) + 162.*std::pow(x,5)*std::pow(y,2) 
                        + 162.*std::pow(x,3)*std::pow(y,6) + 162.*std::pow(x,3)*std::pow(y,4) 
                        + 36.*std::pow(x,3)*std::pow(y,2) );
    ip_BLM_res[1] += A2*A2 * ( 729.*std::pow(y,13) + 1458.*std::pow(y,11) + 1053.*std::pow(y,9) 
                        + 324.*std::pow(y,7) + 36.*std::pow(y,5) );
    ip_BLM_res[1] += A2*A3 * ( 1458.*std::pow(x,4)*std::pow(y,9) + 1944.*std::pow(x,4)*std::pow(y,7) 
                        + 810.*std::pow(x,4)*std::pow(y,5) + 108.*std::pow(x,4)*std::pow(y,3) 
                        + 972.*std::pow(x,2)*std::pow(y,9) + 1296.*std::pow(x,2)*std::pow(y,7) 
                        + 540.*std::pow(x,2)*std::pow(y,5) + 72.*std::pow(x,2)*std::pow(y,3));
    ip_BLM_res[1] += A2 * ( 27.*std::pow(y,5) + 18.*std::pow(y,3) + 2.*y );
    ip_BLM_res[1] += A3*A3 * ( 729.*std::pow(x,8)*std::pow(y,5) + 486.*std::pow(x,8)*std::pow(y,3) 
                        + 81.*std::pow(x,8)*y + 972.*std::pow(x,6)*std::pow(y,5) 
                        + 648.*std::pow(x,6)*std::pow(y,3) + 108.*std::pow(x,6)*y 
                        + 324.*std::pow(x,4)*std::pow(y,5) + 216.*std::pow(x,4)*std::pow(y,3) 
                        + 36.*std::pow(x,4)*y );
    ip_BLM_res[1] += A3*A5 * ( 729.*std::pow(x,7)*std::pow(y,6) + 729.*std::pow(x,7)*std::pow(y,4) 
                        + 162.*std::pow(x,7)*std::pow(y,2) + 729.*std::pow(x,5)*std::pow(y,6) 
                        + 729.*std::pow(x,5)*std::pow(y,4) + 162.*std::pow(x,5)*std::pow(y,2) 
                        + 162.*std::pow(x,3)*std::pow(y,6) + 162.*std::pow(x,3)*std::pow(y,4) 
                        + 36.*std::pow(x,3)*std::pow(y,2) );
    ip_BLM_res[1] += A3*A6 * (729.*std::pow(x,3)*std::pow(y,10) + 1215.*std::pow(x,3)*std::pow(y,8) 
                        + 648.*std::pow(x,3)*std::pow(y,6) + 108.*std::pow(x,3)*std::pow(y,4) 
                        + 243.*x*std::pow(y,10) + 405.*x*std::pow(y,8) 
                        + 216.*x*std::pow(y,6) + 36.*x*std::pow(y,4) );
    ip_BLM_res[1] += A3 * ( 9.*std::pow(x,4)*y + 6.*std::pow(x,2)*y );
    ip_BLM_res[1] += A5 * ( 18.*std::pow(x,3)*std::pow(y,2) + 6.*std::pow(x,3) 
                        + 6.*x*std::pow(y,2) + 2.*x );
    ip_BLM_res[1] *= 3. * a * std::exp( 81.*A1*std::pow(x,8)/4. + 27.*A1*std::pow(x,6) + 9.*A1*std::pow(x,4) 
                        + 81.*A2*std::pow(y,8)/4. + 27.*A2*std::pow(y,6) + 9.*A2*std::pow(y,4) 
                        + 81.*A3*std::pow(x,4)*std::pow(y,4)/2. + 27.*A3*std::pow(x,4)*std::pow(y,2) 
                        + 27.*A3*std::pow(x,2)*std::pow(y,4) + 18.*A3*std::pow(x,2)*std::pow(y,2));

    return std::move(ip_BLM_res);
}

template<MaterialDescription descr>
void ManufactureAffineBLMResidual(mfem::FiniteElementSpace& fespace, Material& material, mfem::Vector& BLM_residual)
{
    BLM_residual = 0.;

    const int NE = fespace.GetNE();
    const int dim = fespace.GetMesh()->SpaceDimension();
    mfem::Vector N, ip_res(dim);
    mfem::Array<int> vdofs;
    double weight;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = fespace.GetFE(el);
        int dof = FE->GetDof();
        N.SetSize(dof);
        vdofs.SetSize(dim*dof);
        fespace.GetElementVDofs(el, vdofs);

        // 4* required to achieve convergence as expected
        const mfem::IntegrationRule* int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 4*FE->GetOrder());
        mfem::ElementTransformation* Tr = fespace.GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            FE->CalcShape(int_point, N);
            Tr->SetIntPoint(&int_point);
            weight = int_point.weight*Tr->Weight();

            if constexpr (descr == MaterialDescription::AffineIsotropic)
            {
                ip_res= GetIPAffineIsotropicBLMResidual(Tr, int_point, material);
            }
            else if constexpr (descr == MaterialDescription::AffineFung)
            {
                ip_res = GetIPAffineFungBLMResidual(Tr, int_point, material);
            }

            for (int i=0; i<dof; i++)
            {
                BLM_residual[vdofs[i]] -= N[i]*ip_res[0]*weight;
                BLM_residual[vdofs[i+dof]] -= N[i]*ip_res[1]*weight;
            }
        }
    }    
}

template void ManufactureAffineBLMResidual<MaterialDescription::AffineIsotropic>(mfem::FiniteElementSpace& fespace, 
                                            Material& material, mfem::Vector& BLM_residual);

template void ManufactureAffineBLMResidual<MaterialDescription::AffineFung>(mfem::FiniteElementSpace& fespace, 
                                            Material& material, mfem::Vector& BLM_residual);
