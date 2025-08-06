#include "MethodOfManufacturedSolutions.hpp"

void PopulateBoundaryVals(mfem::GridFunction& exact, mfem::Array<int>& bc_dof_list, mfem::Vector& x)
{
    for(int ii=0; ii<bc_dof_list.Size(); ii++)
    {    
        x[bc_dof_list[ii]] = exact[bc_dof_list[ii]];
    }
}

void ComputeError(const mfem::Vector& solved, const mfem::GridFunction& exact, mfem::GridFunction& error)
{
    for(int ii=0; ii<exact.FESpace()->GetVSize(); ii++)
    {
        error[ii] = std::abs(solved[ii] - exact[ii]);
    }    
}

double ComputeTotalError(const mfem::Vector& solved, const mfem::Vector& exact)
{
    MFEM_VERIFY(solved.Size() == exact.Size(), "Solved-for and exact solutions must have the same size to compute error.");
    double total_error = 0.;
    for (int ii=0; ii<solved.Size(); ii++) 
    {
        total_error += std::abs(solved[ii] - exact[ii]);
    }
    return total_error;
}

void ComputeExactDisplacements(mfem::GridFunction& u_exact)
{
    int NE = u_exact.FESpace()->GetNE();
    int dim = u_exact.FESpace()->GetMesh()->SpaceDimension();
    mfem::Array<int> u_vdofs;
    mfem::DenseMatrix NodeCoordinates;

    u_exact = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u_exact.FESpace()->GetFE(el);
        int dof = FE->GetDof();
        
        NodeCoordinates.SetSize(dim, dof);
        NodeCoordinates = 0.;
        
        mfem::ElementTransformation *Tr = u_exact.FESpace()->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, NodeCoordinates);

        u_vdofs.SetSize(dim*dof);
        u_exact.FESpace()->GetElementVDofs(el, u_vdofs);

        if (dim == 2)
        {
            for(int jj=0; jj<dof; jj++)
            { 
                u_exact[u_vdofs[jj]] = std::pow(NodeCoordinates(0,jj), 3);
                u_exact[u_vdofs[jj+dof]] = std::pow(NodeCoordinates(1,jj), 3);
            }
        }
        else if (dim == 3)
        {
            for(int jj=0; jj<dof; jj++)
            { 
                u_exact[u_vdofs[jj]] = std::pow(NodeCoordinates(0,jj), 3);
                u_exact[u_vdofs[jj+dof]] = std::pow(NodeCoordinates(1,jj), 3);
                u_exact[u_vdofs[jj+2*dof]] = std::pow(NodeCoordinates(2,jj), 3);
            }
        }
    }
}

void ComputeExactMicroDisplacementGradients(mfem::GridFunction& phi_exact)
{
    int NE = phi_exact.FESpace()->GetNE();
    int dim = phi_exact.FESpace()->GetMesh()->SpaceDimension();
    mfem::Array<int> phi_vdofs;
    mfem::DenseMatrix NodeCoordinates;

    phi_exact = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = phi_exact.FESpace()->GetFE(el);
        int dof = FE->GetDof();
        
        NodeCoordinates.SetSize(dim, dof);
        NodeCoordinates = 0.;
        
        mfem::ElementTransformation *Tr = phi_exact.FESpace()->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, NodeCoordinates);

        phi_vdofs.SetSize(dim*dim*dof);
        phi_exact.FESpace()->GetElementVDofs(el, phi_vdofs);

        if (dim == 2)
        {
            for(int jj=0; jj<dof; jj++)
            {
                phi_exact[phi_vdofs[jj]] = std::pow(NodeCoordinates(0,jj), 2);
                phi_exact[phi_vdofs[jj+dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(1,jj), 2);
                phi_exact[phi_vdofs[jj+2*dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(1,jj), 2);
                phi_exact[phi_vdofs[jj+3*dof]] = std::pow(NodeCoordinates(1,jj), 2);
            }
        }
        else if (dim == 3)
        {
            for(int jj=0; jj<dof; jj++)
            {
                phi_exact[phi_vdofs[jj]] = std::pow(NodeCoordinates(0,jj), 2);
                phi_exact[phi_vdofs[jj+dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(1,jj), 2);
                phi_exact[phi_vdofs[jj+2*dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(2,jj), 2);
                phi_exact[phi_vdofs[jj+3*dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(1,jj), 2);
                phi_exact[phi_vdofs[jj+4*dof]] = std::pow(NodeCoordinates(1,jj), 2);
                phi_exact[phi_vdofs[jj+5*dof]] = std::pow(NodeCoordinates(1,jj), 2) + std::pow(NodeCoordinates(2,jj), 2);
                phi_exact[phi_vdofs[jj+6*dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(2,jj), 2);
                phi_exact[phi_vdofs[jj+7*dof]] = std::pow(NodeCoordinates(1,jj), 2) + std::pow(NodeCoordinates(2,jj), 2);
                phi_exact[phi_vdofs[jj+8*dof]] = std::pow(NodeCoordinates(2,jj), 2);
            }
        }
    }
}

mfem::Vector ComputeMindlinf2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(2), f(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);

    double lambda = MicroMat.Get_lambda()->Eval(*Tr, int_point);
    double mu = MicroMat.Get_mu()->Eval(*Tr, int_point);
    double b1 = MicroMat.Get_b1()->Eval(*Tr, int_point);
    double b2 = MicroMat.Get_b2()->Eval(*Tr, int_point);
    double b3 = MicroMat.Get_b3()->Eval(*Tr, int_point);
    double g1 = MicroMat.Get_g1()->Eval(*Tr, int_point);
    double g2 = MicroMat.Get_g2()->Eval(*Tr, int_point);
    
    // fx
    f(0) = 6.*x*(2.*mu + b2 + 4.*g2 + b3 + lambda + b1 + 2.*g1);
    f(0) -= (2.*x + 2.*y)*(b2 + 2.*g2 + b3);
    f(0) -= 2.*x*(b1 + g1);

    // fy
    f(1) = 6.*y*(2.*mu + b2 + 4.*g2 + b3 + lambda + b1 + 2.*g1);
    f(1) -= (2.*x + 2.*y)*(b2 + 2.*g2 + b3);
    f(1) -= 2.*y*(b1 + g1);
    
    return std::move(f);
}

mfem::Vector ComputeEringenf2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(2), f(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);

    double lambda = MicroMat.Get_lambda()->Eval(*Tr, int_point);
    double mu = MicroMat.Get_mu()->Eval(*Tr, int_point);
    double eta = MicroMat.Get_b1()->Eval(*Tr, int_point);
    double nu = MicroMat.Get_b2()->Eval(*Tr, int_point);
    double kappa = MicroMat.Get_b3()->Eval(*Tr, int_point);
    double tau = MicroMat.Get_g1()->Eval(*Tr, int_point);
    double sigma = MicroMat.Get_g2()->Eval(*Tr, int_point);

    // fx
    f(0) = 6.*x*(lambda + tau + eta + 2.*mu + 2.*sigma + nu + kappa);
    f(0) += 2.*x*eta;
    f(0) += (2.*x + 2.*y)*(kappa + nu);

    // fy
    f(1) = 6.*y*(lambda + tau + eta + 2.*mu + 2.*sigma + nu + kappa);
    f(1) += 2.*y*eta;
    f(1) += (2.*x + 2.*y)*(kappa + nu);

    return std::move(f);
}

mfem::Vector ComputeMindlinPsi2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                    MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(2), Psi(3); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);

    double b1 = MicroMat.Get_b1()->Eval(*Tr, int_point);
    double b2 = MicroMat.Get_b2()->Eval(*Tr, int_point);
    double b3 = MicroMat.Get_b3()->Eval(*Tr, int_point);
    double g1 = MicroMat.Get_g1()->Eval(*Tr, int_point);
    double g2 = MicroMat.Get_g2()->Eval(*Tr, int_point);
    double A1 = MicroMat.Get_A1()->Eval(*Tr, int_point);
    double A2 = MicroMat.Get_A2()->Eval(*Tr, int_point);
    double A3 = MicroMat.Get_A3()->Eval(*Tr, int_point);
    double A4 = MicroMat.Get_A4()->Eval(*Tr, int_point);
    double A5 = MicroMat.Get_A5()->Eval(*Tr, int_point);
    double A8 = MicroMat.Get_A8()->Eval(*Tr, int_point);
    double A10 = MicroMat.Get_A10()->Eval(*Tr, int_point);
    double A11 = MicroMat.Get_A11()->Eval(*Tr, int_point);
    double A13 = MicroMat.Get_A13()->Eval(*Tr, int_point);
    double A14 = MicroMat.Get_A14()->Eval(*Tr, int_point);
    double A15 = MicroMat.Get_A15()->Eval(*Tr, int_point);

    // Psixx
    Psi(0) = 6.*(A1 + A2) + 4.*A3 + 2.*A4;
    Psi(0) += 4.*(A5 + A11) + 2.*(A8 + A10);
    Psi(0) += 2.*(A13 + A14 + A15);
    Psi(0) += std::pow(x,2)*(2.*b2 + 2.*b3 + 6.*g2);
    Psi(0) += (std::pow(x,2) + std::pow(y,2))*(3.*g1 + 2.*b1);
    
    //Psiyy
    Psi(1) = 6.*(A1 + A2) + 4.*A3 + 2.*A4;
    Psi(1) += 4.*(A5 + A11) + 2.*(A8 + A10);
    Psi(1) += 2.*(A13 + A14 + A15);
    Psi(1) += std::pow(y,2)*(2.*b2 + 2.*b3 + 6.*g2);
    Psi(1) += (std::pow(x,2) + std::pow(y,2))*(3.*g1 + 2.*b1);
    
    //Psixy
    Psi(2) = 2.*A4;
    Psi(2) += 4.*(A5 + A10 + A11) + 2.*A8;
    Psi(2) += 2.*(A13 + A15) + 4.*A14;
    Psi(2) -= (std::pow(x,2) + std::pow(y,2))*(b2 + b3);
    
    return std::move(Psi);
}

mfem::Vector ComputeEringenPsi2D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                    MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(2), Psi(3); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);

    double eta = MicroMat.Get_eta()->Eval(*Tr, int_point);
    double nu = MicroMat.Get_nu()->Eval(*Tr, int_point);
    double kappa = MicroMat.Get_kappa()->Eval(*Tr, int_point);
    double tau = MicroMat.Get_tau()->Eval(*Tr, int_point);
    double sigma = MicroMat.Get_sigma()->Eval(*Tr, int_point);
    double tau1 = MicroMat.Get_tau1()->Eval(*Tr, int_point);
    double tau2 = MicroMat.Get_tau2()->Eval(*Tr, int_point);
    double tau3 = MicroMat.Get_tau3()->Eval(*Tr, int_point);
    double tau4 = MicroMat.Get_tau4()->Eval(*Tr, int_point);
    double tau5 = MicroMat.Get_tau5()->Eval(*Tr, int_point);
    double tau6 = MicroMat.Get_tau6()->Eval(*Tr, int_point);
    double tau7 = MicroMat.Get_tau7()->Eval(*Tr, int_point);
    double tau8 = MicroMat.Get_tau8()->Eval(*Tr, int_point);
    double tau9 = MicroMat.Get_tau9()->Eval(*Tr, int_point);
    double tau10 = MicroMat.Get_tau10()->Eval(*Tr, int_point);
    double tau11 = MicroMat.Get_tau11()->Eval(*Tr, int_point);

    // Psixx
    Psi(0) = 4.*tau1 + 6.*tau2 + 2.*tau3;
    Psi(0) += 2.*(tau4 + tau7) + 6.*tau5 + 4.*tau6;
    Psi(0) += 4.*tau8 + 2.*(tau9 + tau10 + tau11);
    Psi(0) -= 3.*std::pow(x,2)*(eta + kappa + nu) + 3.*std::pow(y,2)*eta;
    Psi(0) += std::pow(x,2)*(2.*sigma - nu - kappa + tau - eta);
    Psi(0) += std::pow(y,2)*(tau - eta);

    // Psiyy
    Psi(1) = 4.*tau1 + 6.*tau2 + 2.*tau3;
    Psi(1) += 2.*(tau4 + tau7) + 6.*tau5 + 4.*tau6;
    Psi(1) += 4.*tau8 + 2.*(tau9 + tau10 + tau11);
    Psi(1) -= 3.*std::pow(x,2)*eta + 3.*std::pow(y,2)*(eta + kappa + nu);
    Psi(1) += std::pow(x,2)*(tau - eta);
    Psi(1) += std::pow(y,2)*(2.*sigma - nu - kappa + tau - eta);
    
    // Psixy
    Psi(2) = 4.*tau1 + 2.*tau3;
    Psi(2) += 2.*tau4 + 4.*tau7;
    Psi(2) += 4.*(tau8 + tau11) + 2.*(tau9 + tau10);
    Psi(2) += (std::pow(x,2) + std::pow(y,2))*(2.*sigma - nu - kappa);

    return std::move(Psi);
}

mfem::Vector ComputeMindlinf3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(3), f(3);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);
    double z = ipc(2);

    double lambda = MicroMat.Get_lambda()->Eval(*Tr, int_point);
    double mu = MicroMat.Get_mu()->Eval(*Tr, int_point);
    double b1 = MicroMat.Get_b1()->Eval(*Tr, int_point);
    double b2 = MicroMat.Get_b2()->Eval(*Tr, int_point);
    double b3 = MicroMat.Get_b3()->Eval(*Tr, int_point);
    double g1 = MicroMat.Get_g1()->Eval(*Tr, int_point);
    double g2 = MicroMat.Get_g2()->Eval(*Tr, int_point);

    // fx
    f(0) = 6.*x*(2.*mu + b2 + 4.*g2 + b3 + lambda + b1 + 2.*g1);
    f(0) -= (2.*x + 2.*y + 2.*z)*(b2 + 2.*g2 + b3);
    f(0) -= 2.*x*(b1 + g1);

    // fy
    f(1) = 6.*y*(2.*mu + b2 + 4.*g2 + b3 + lambda + b1 + 2.*g1);
    f(1) -= (2.*x + 2.*y + 2.*z)*(b2 + 2.*g2 + b3);
    f(1) -= 2.*y*(b1 + g1);

    // fz
    f(2) = 6.*z*(2.*mu + b2 + 4.*g2 + b3 + lambda + b1 + 2.*g1);
    f(2) -= (2.*x + 2.*y + 2.*z)*(b2 + 2.*g2 + b3);
    f(2) -= 2.*z*(b1 + g1);

    return std::move(f);
}

mfem::Vector ComputeEringenf3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                    MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(3), f(3);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);
    double z = ipc(2);

    double lambda = MicroMat.Get_lambda()->Eval(*Tr, int_point);
    double mu = MicroMat.Get_mu()->Eval(*Tr, int_point);
    double eta = MicroMat.Get_b1()->Eval(*Tr, int_point);
    double nu = MicroMat.Get_b2()->Eval(*Tr, int_point);
    double kappa = MicroMat.Get_b3()->Eval(*Tr, int_point);
    double tau = MicroMat.Get_g1()->Eval(*Tr, int_point);
    double sigma = MicroMat.Get_g2()->Eval(*Tr, int_point);

    // fx
    f(0) = 6.*x*(lambda + tau + eta + 2.*mu + 2.*sigma + nu + kappa);
    f(0) += 2.*x*eta;
    f(0) += (2.*x + 2.*y + 2.*z)*(kappa + nu);

    // fy
    f(1) = 6.*y*(lambda + tau + eta + 2.*mu + 2.*sigma + nu + kappa);
    f(1) += 2.*y*eta;
    f(1) += (2.*x + 2.*y + 2.*z)*(kappa + nu);

    // fz
    f(2) = 6.*z*(lambda + tau + eta + 2.*mu + 2.*sigma + nu + kappa);
    f(2) += 2.*z*eta;
    f(2) += (2.*x + 2.*y + 2.*z)*(kappa + nu);

    return std::move(f);
}


mfem::Vector ComputeMindlinPsi3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                    MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(3), Psi(6); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);
    double z = ipc(2);

    double b1 = MicroMat.Get_b1()->Eval(*Tr, int_point);
    double b2 = MicroMat.Get_b2()->Eval(*Tr, int_point);
    double b3 = MicroMat.Get_b3()->Eval(*Tr, int_point);
    double g1 = MicroMat.Get_g1()->Eval(*Tr, int_point);
    double g2 = MicroMat.Get_g2()->Eval(*Tr, int_point);
    double A1 = MicroMat.Get_A1()->Eval(*Tr, int_point);
    double A2 = MicroMat.Get_A2()->Eval(*Tr, int_point);
    double A3 = MicroMat.Get_A3()->Eval(*Tr, int_point);
    double A4 = MicroMat.Get_A4()->Eval(*Tr, int_point);
    double A5 = MicroMat.Get_A5()->Eval(*Tr, int_point);
    double A8 = MicroMat.Get_A8()->Eval(*Tr, int_point);
    double A10 = MicroMat.Get_A10()->Eval(*Tr, int_point);
    double A11 = MicroMat.Get_A11()->Eval(*Tr, int_point);
    double A13 = MicroMat.Get_A13()->Eval(*Tr, int_point);
    double A14 = MicroMat.Get_A14()->Eval(*Tr, int_point);
    double A15 = MicroMat.Get_A15()->Eval(*Tr, int_point);
    
    // Psixx
    Psi(0) = 8.*(A1 + A2) + 6.*A3;
    Psi(0) += 2.*(A4 + A8 + A13 + A15);
    Psi(0) += 2.*(A10 + A14) + 4.*(A5 + A11);
    Psi(0) += std::pow(x,2)*(2.*b2 + 2.*b3 + 6.*g2);
    Psi(0) += (std::pow(x,2) + std::pow(y,2) + std::pow(z,2))*(2.*b1 + 3.*g1);

    // Psiyy
    Psi(1) = 8.*(A1 + A2) + 6.*A3;
    Psi(1) += 2.*(A4 + A8 + A13 + A15);
    Psi(1) += 2.*(A10 + A14) + 4.*(A5 + A11);
    Psi(1) += std::pow(y,2)*(2.*b2 + 2.*b3 + 6.*g2);
    Psi(1) += (std::pow(x,2) + std::pow(y,2) + std::pow(z,2))*(2.*b1 + 3.*g1);

    // Psizz
    Psi(2) = 8.*(A1 + A2) + 6.*A3;
    Psi(2) += 2.*(A4 + A8 + A13 + A15);
    Psi(2) += 2.*(A10 + A14) + 4.*(A5 + A11);
    Psi(2) += std::pow(z,2)*(2.*b2 + 2.*b3 + 6.*g2);
    Psi(2) += (std::pow(x,2) + std::pow(y,2) + std::pow(z,2))*(2.*b1 + 3.*g1);

    // Psiyz
    Psi(3) = 2.*(A4 + A8 + A13 + A15);
    Psi(3) += 4.*(A5 + A10 + A11 + A14);
    Psi(3) -= (std::pow(y,2) + std::pow(z,2))*(b2 + b3);

    // Psixz
    Psi(4) = 2.*(A4 + A8 + A13 + A15);
    Psi(4) += 4.*(A5 + A10 + A11 + A14);
    Psi(4) -= (std::pow(x,2) + std::pow(z,2))*(b2 + b3);

    //Psixy
    Psi(5) = 2.*(A4 + A8 + A13 + A15);
    Psi(5) += 4.*(A5 + A10 + A11 + A14);
    Psi(5) -= (std::pow(x,2) + std::pow(y,2))*(b2 + b3);

    return std::move(Psi);
}


mfem::Vector ComputeEringenPsi3D(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                   MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(3), Psi(6); // Psi uses Voigt ordering
    
    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    double x = ipc(0);
    double y = ipc(1);
    double z = ipc(2);

    double eta = MicroMat.Get_eta()->Eval(*Tr, int_point);
    double nu = MicroMat.Get_nu()->Eval(*Tr, int_point);
    double kappa = MicroMat.Get_kappa()->Eval(*Tr, int_point);
    double tau = MicroMat.Get_tau()->Eval(*Tr, int_point);
    double sigma = MicroMat.Get_sigma()->Eval(*Tr, int_point);
    double tau1 = MicroMat.Get_tau1()->Eval(*Tr, int_point);
    double tau2 = MicroMat.Get_tau2()->Eval(*Tr, int_point);
    double tau3 = MicroMat.Get_tau3()->Eval(*Tr, int_point);
    double tau4 = MicroMat.Get_tau4()->Eval(*Tr, int_point);
    double tau5 = MicroMat.Get_tau5()->Eval(*Tr, int_point);
    double tau6 = MicroMat.Get_tau6()->Eval(*Tr, int_point);
    double tau7 = MicroMat.Get_tau7()->Eval(*Tr, int_point);
    double tau8 = MicroMat.Get_tau8()->Eval(*Tr, int_point);
    double tau9 = MicroMat.Get_tau9()->Eval(*Tr, int_point);
    double tau10 = MicroMat.Get_tau10()->Eval(*Tr, int_point);
    double tau11 = MicroMat.Get_tau11()->Eval(*Tr, int_point);

    // Psixx
    Psi(0) = 4.*tau1 + 8.*tau2 + 2.*tau3;
    Psi(0) += 2.*(tau4 + tau7) + 8.*tau5 + 6.*tau6;
    Psi(0) += 4.*tau8 + 2.*(tau9 + tau10 + tau11);
    Psi(0) -= 3.*std::pow(x,2)*(eta + kappa + nu);
    Psi(0) -= 3.*(std::pow(y,2) + std::pow(z,2))*eta;
    Psi(0) += std::pow(x,2)*(2.*sigma - nu - kappa + tau - eta); 
    Psi(0) += (std::pow(y,2) + std::pow(z,2))*(tau - eta);

    // Psiyy
    Psi(1) = 4.*tau1 + 8.*tau2 + 2.*tau3;
    Psi(1) += 2.*(tau4 + tau7) + 8.*tau5 + 6.*tau6;
    Psi(1) += 4.*tau8 + 2.*(tau9 + tau10 + tau11);
    Psi(1) -= 3.*std::pow(y,2)*(eta + kappa + nu);
    Psi(1) -= 3.*(std::pow(x,2) + std::pow(z,2))*eta;
    Psi(1) += std::pow(y,2)*(2.*sigma - nu - kappa + tau - eta);
    Psi(1) += (std::pow(x,2) + std::pow(z,2))*(tau - eta); 

    // Psizz
    Psi(2) = 4.*tau1 + 8.*tau2 + 2.*tau3;
    Psi(2) += 2.*(tau4 + tau7) + 8.*tau5 + 6.*tau6;
    Psi(2) += 4.*tau8 + 2.*(tau9 + tau10 + tau11);
    Psi(2) -= 3.*std::pow(z,2)*(eta + kappa + nu);
    Psi(2) -= 3.*(std::pow(x,2) + std::pow(y,2))*eta;
    Psi(2) += std::pow(z,2)*(2.*sigma - nu - kappa + tau - eta);
    Psi(2) += (std::pow(x,2) + std::pow(y,2))*(tau - eta); 

    // Psiyz
    Psi(3) = 4.*tau1 + 2.*tau3;
    Psi(3) += 2.*tau4 + 4.*tau7;
    Psi(3) += 4.*(tau8 + tau11) + 2.*(tau9 + tau10);
    Psi(3) += (std::pow(y,2) + std::pow(z,2))*(2.*sigma - nu - kappa);

    // Psixz
    Psi(4) = 4.*tau1 + 2.*tau3;
    Psi(4) += 2.*tau4 + 4.*tau7;
    Psi(4) += 4.*(tau8 + tau11) + 2.*(tau9 + tau10);
    Psi(4) += (std::pow(x,2) + std::pow(z,2))*(2.*sigma - nu - kappa);

    // Psixy
    Psi(5) = 4.*tau1 + 2.*tau3;
    Psi(5) += 2.*tau4 + 4.*tau7;
    Psi(5) += 4.*(tau8 + tau11) + 2.*(tau9 + tau10);
    Psi(5) += (std::pow(x,2) + std::pow(y,2))*(2.*sigma - nu - kappa); 

    return std::move(Psi);
}

void Populatef(mfem::FiniteElementSpace* u_space, MicromorphicMaterial& MicroMat, mfem::Vector& b)
{
    int NE = u_space->GetNE();
    int dim = u_space->GetMesh()->SpaceDimension();
    mfem::Vector N, f(dim);
    mfem::Array<int> u_vdofs;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u_space->GetFE(el);

        int dof = FE->GetDof();
        N.SetSize(dof);
        u_vdofs.SetSize(dim*dof);
        u_space->GetElementVDofs(el,u_vdofs);

        const mfem::IntegrationRule* int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation* Tr = u_space->GetElementTransformation(el);

        if (dim == 2)
        {
            for(int ip=0; ip<int_rule->GetNPoints(); ip++)
            {
                const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
                FE->CalcShape(int_point, N);
                
                if (MicroMat.GetMaterialDescription() == Formulation::Mindlin)
                {
                    f = ComputeMindlinf2D(Tr, int_point, MicroMat);
                } 
                else if (MicroMat.GetMaterialDescription() == Formulation::Eringen)
                {
                    f = ComputeEringenf2D(Tr, int_point, MicroMat);
                }
                
                for(int kk=0; kk<dof; kk++)
                {
                    b[u_vdofs[kk]] -= int_point.weight * Tr->Weight() * N(kk) * f(0);
                    b[u_vdofs[kk+dof]] -= int_point.weight * Tr->Weight() * N(kk) * f(1); 
                }
            }
        }
        else if (dim == 3)
        {
            for(int ip=0; ip<int_rule->GetNPoints(); ip++)
            {
                const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
                FE->CalcShape(int_point, N);
                
                if (MicroMat.GetMaterialDescription() == Formulation::Mindlin)
                {
                    f = ComputeMindlinf3D(Tr, int_point, MicroMat);
                } 
                else if (MicroMat.GetMaterialDescription() == Formulation::Eringen)
                {
                    f = ComputeEringenf3D(Tr, int_point, MicroMat);
                }
                
                for(int kk=0; kk<dof; kk++)
                {
                    b[u_vdofs[kk]] -= int_point.weight * Tr->Weight() * N(kk) * f(0);
                    b[u_vdofs[kk+dof]] -= int_point.weight * Tr->Weight() * N(kk) * f(1);
                    b[u_vdofs[kk+2*dof]] -= int_point.weight * Tr->Weight() * N(kk) * f(2);
                }
            }
        }
    }
}

void PopulatePsi(mfem::FiniteElementSpace* phi_space, MicromorphicMaterial& MicroMat, mfem::Vector& b)
{
    int NE = phi_space->GetNE();
    int dim = phi_space->GetMesh()->SpaceDimension();
    mfem::Vector N, Psi(dim*(dim+1)/2);
    mfem::Array<int> phi_vdofs;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = phi_space->GetFE(el);

        int dof = FE->GetDof();
        N.SetSize(dof);
        phi_vdofs.SetSize(dim*dim*dof);
        phi_space->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = phi_space->GetElementTransformation(el);

        if (dim == 2)
        {
            for(int ip=0; ip<int_rule->GetNPoints(); ip++)
            {
                const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
                FE->CalcShape(int_point, N);

                if (MicroMat.GetMaterialDescription() == Formulation::Mindlin)
                {
                    Psi = ComputeMindlinPsi2D(Tr, int_point, MicroMat); // Only 3 components computed
                } 
                else if (MicroMat.GetMaterialDescription() == Formulation::Eringen)
                {
                    Psi = ComputeEringenPsi2D(Tr, int_point, MicroMat); // Only 3 components computed
                }

                for(int kk=0; kk<dof;kk++)
                {
                    b[phi_vdofs[kk]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(0);
                    b[phi_vdofs[kk+dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(2);
                    b[phi_vdofs[kk+2*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(2);
                    b[phi_vdofs[kk+3*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(1);
                }
            }
        }
        else if (dim == 3)
        {
            for(int ip=0; ip<int_rule->GetNPoints(); ip++)
            {
                const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
                FE->CalcShape(int_point, N);
                
                if (MicroMat.GetMaterialDescription() == Formulation::Mindlin)
                {
                    Psi = ComputeMindlinPsi3D(Tr, int_point, MicroMat); // Only 6 components computed
                } 
                else if (MicroMat.GetMaterialDescription() == Formulation::Eringen)
                {
                    Psi = ComputeEringenPsi3D(Tr, int_point, MicroMat); // Only 6 components computed
                }
                
                for(int kk=0; kk<dof;kk++)
                {
                    b[phi_vdofs[kk]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(0);
                    b[phi_vdofs[kk+dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(5);
                    b[phi_vdofs[kk+2*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(4);
                    b[phi_vdofs[kk+3*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(5);
                    b[phi_vdofs[kk+4*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(1);
                    b[phi_vdofs[kk+5*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(3);
                    b[phi_vdofs[kk+6*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(4);
                    b[phi_vdofs[kk+7*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(3);
                    b[phi_vdofs[kk+8*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Psi(2);
                }
            }
        }
    }
}
