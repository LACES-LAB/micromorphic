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

mfem::Vector ComputeIntPointBLMResidual(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                        MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(2), ip_BLM_res(2);

    Tr->SetIntPoint(&int_point);
    Tr->Transform(int_point, ipc);
    
    double x = ipc(0);
    double y = ipc(1);
    double lambda = MicroMat.Get_lambda()->Eval(*Tr, int_point);
    double mu = MicroMat.Get_mu()->Eval(*Tr,int_point);
    double eta = MicroMat.Get_eta()->Eval(*Tr,int_point);
    double nu = MicroMat.Get_nu()->Eval(*Tr,int_point);
    double kappa = MicroMat.Get_kappa()->Eval(*Tr,int_point);
    double tau = MicroMat.Get_tau()->Eval(*Tr,int_point);
    double sigma = MicroMat.Get_sigma()->Eval(*Tr,int_point);

    // R_1 component 
    ip_BLM_res[0] = -6. * x * (lambda+tau) * (3.*std::pow(x,2) + 1.) * (18.*std::pow(x,4) + 12.*std::pow(x,2)
                        + 9.*std::pow(y,4) + 6.*std::pow(y,2) + 1.);
    ip_BLM_res[0] -= 12. * x * (mu+sigma) * (3.*std::pow(x,2) + 1.)*(18.*std::pow(x,4) + 12.*std::pow(x,2) + 1.);
    ip_BLM_res[0] -= 4. * eta * x * (3.*std::pow(x,2) + 1.) * (18.*std::pow(x,4) + 21.*std::pow(x,2)
                        + 9.*std::pow(y,4) + 12.*std::pow(y,2) + 2.);
    ip_BLM_res[0] -= 2. * kappa * (3.*std::pow(x,2) + 1.)*(36.*std::pow(x,5) + 42.*std::pow(x,3) + 12.*std::pow(y,3)
                        + 18.*std::pow(x,2)*std::pow(y,3) + 6.*std::pow(x,2)*y + 4.*x + 27.*std::pow(y,5) + y);
    ip_BLM_res[0] -= 2. * nu * (3.*std::pow(x,2) + 1.)*(36.*std::pow(x,5) + 9.*std::pow(x,4)*y + 42.*std::pow(x,3)
                        + 18.*std::pow(x,2)*std::pow(y,3) + 6.*std::pow(x,2)*y + 4.*x + 6.*std::pow(y,3) + y);

    // R_2 component 
    ip_BLM_res[1] = -6. * y * (lambda + tau) * (3.*std::pow(y,2) + 1.) * (9.*std::pow(x,4) + 6.*std::pow(x,2)
                        + 18.*std::pow(y,4) + 12.*std::pow(y,2) + 1.);
    ip_BLM_res[1]  -= 12. * y * (mu + sigma) * (3.*std::pow(y,2) + 1.) * (18.*std::pow(y,4) + 12.*std::pow(y,2) + 1.);
    ip_BLM_res[1]  -= 4. * eta * y * (3.*std::pow(y,2) + 1.) * (9.*std::pow(x,4) + 12.*std::pow(x,2) 
                        + 18.*std::pow(y,4) + 21.*std::pow(y,2) + 2.);
    ip_BLM_res[1]  -= 2. * kappa * (3.*std::pow(y,2) + 1.)*(27.*std::pow(x,5) + 18.*std::pow(x,3)*std::pow(y,2)
                        + 12.*std::pow(x,3) + 6.*x*std::pow(y,2) + x + 36.*std::pow(y,5) + 42.*std::pow(y,3) + 4.*y);
    ip_BLM_res[1]  -= 2. * nu * (3.*std::pow(y,2) + 1.)*(18.*std::pow(x,3)*std::pow(y,2) + 6.*std::pow(x,3)
                        + 9.*x*std::pow(y,4) + 6.*x*std::pow(y,2) + x + 36.*std::pow(y,5) + 42.*std::pow(y,3) + 4.*y);

    return std::move(ip_BLM_res);
}

void ComputeExactFiniteDeformationBLMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                                MicromorphicMaterial& MicroMat, mfem::Vector& BLM_residual)
{
    int NE = fespaces[0]->GetNE();
    int dim = fespaces[0]->GetMesh()->SpaceDimension();
    mfem::Vector N, ip_res(dim);
    mfem::Array<int> u_vdofs;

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

            ip_res = ComputeIntPointBLMResidual(Tr, int_point, MicroMat);

            for (int i=0; i<dof; i++)
            {
                BLM_residual[u_vdofs[i]] += int_point.weight * Tr->Weight() * N[i] * ip_res[0];
                BLM_residual[u_vdofs[i+dof]] += int_point.weight * Tr->Weight() * N[i] * ip_res[1];
            }
        }
    }
}

mfem::Vector ComputeIntPointBAMResidual(mfem::ElementTransformation* Tr, const mfem::IntegrationPoint& int_point, 
                                        MicromorphicMaterial& MicroMat)
{
    mfem::Vector ipc(2), ip_BAM_res(4);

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
    
    // R_11 component 
    ip_BAM_res[0] = -2. * tau1 * (3.*std::pow(x,2) + 1.) * (171.*std::pow(x,6) + 108.*std::pow(x,5)*y 
                        + 54.*std::pow(x,4)*std::pow(y,2) + 207.*std::pow(x,4) + 54.*std::pow(x,3)*std::pow(y,3) 
                        + 126.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) + 36.*std::pow(x,2)*std::pow(y,2) 
                        + 56.*std::pow(x,2) + 42.*x*std::pow(y,3) + 38.*x*y + 15.*std::pow(y,4) + 6.*std::pow(y,2) + 2.);
    ip_BAM_res[0] -= 2. * tau2 * (3. * std::pow(x, 2) + 1.) * (171.*std::pow(x,6) + 108.*std::pow(x,5)*y 
                        + 90.*std::pow(x,4)*std::pow(y,2) + 225.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3)
                        + 150.*std::pow(x,3)*y + 90.*std::pow(x,2)*std::pow(y,4) + 78.*std::pow(x,2)*std::pow(y,2) 
                        + 61.*std::pow(x,2) + 36.*x*std::pow(y,5) + 30.*x*std::pow(y,3) + 34.*x*y + 18.*std::pow(y,4) 
                        + 16.*std::pow(y,2) + 3.);
    ip_BAM_res[0] -= 2. * tau3 * std::pow((3.*std::pow(x,2) + 1.),2) * (30.*std::pow(x,4) + 30.*std::pow(x,3)*y 
                        + 9.*std::pow(x,2)*std::pow(y,2) + 25.*std::pow(x,2) + 22.*x*y + 3.*std::pow(y,2) + 1.);
    ip_BAM_res[0] -= 2. * tau4 * (3.*std::pow(x,2) + 1.) *
                        (81.*std::pow(x,6) + 18.*std::pow(x,5)*y + 27.*std::pow(x,4)*std::pow(y,2) + 102.*std::pow(x,4) 
                        + 54.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) 
                        + 18.*std::pow(x,2)*std::pow(y,2) + 28.*std::pow(x,2) + 42.*x*std::pow(y,3) + 16.*x*y 
                        + 15.*std::pow(y,4) + 3.*std::pow(y,2) + 1.);
    ip_BAM_res[0] -= 2. * tau5 * (3. * std::pow(x, 2) + 1.) * (243.*std::pow(x,6) + 54.*std::pow(x,5)*y 
                        + 90.*std::pow(x,4)*std::pow(y,2) + 237.*std::pow(x,4) + 108.*std::pow(x,3)*std::pow(y,3)
                        + 72.*std::pow(x,3)*y + 90.*std::pow(x,2)*std::pow(y,4) + 78.*std::pow(x,2)*std::pow(y,2) 
                        + 61.*std::pow(x,2) + 36.*x*std::pow(y,5) + 60.*x*std::pow(y,3) + 22.*x*y + 30.*std::pow(y,4) 
                        + 16.*std::pow(y,2) + 3.);
    ip_BAM_res[0] -= 2. * tau6 * (3.*std::pow(x,2) + 1.) * (81.*std::pow(x,6) + 18.*std::pow(x,5)*y + 99.*std::pow(x,4) 
                        + 54.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) 
                        + 36.*std::pow(x,2)*std::pow(y,2) + 30.*std::pow(x,2) + 36.*x*std::pow(y,5) + 18.*x*std::pow(y,3) 
                        + 4.*x*y + 15.*std::pow(y,4) + 12.*std::pow(y,2) + 2.);
    ip_BAM_res[0] -= 2. * tau7 * std::pow(3.*std::pow(x,2) + 1., 2)*(27.*std::pow(x,4) + 6.*std::pow(x,3)*y 
                        + 24.*std::pow(x,2) + 2.*x*y + 1.);
    ip_BAM_res[0] -= 2. * tau8 * (3.*std::pow(x,2) + 1.) * (243.*std::pow(x,6) + 54.*std::pow(x,5)*y 
                        + 126.*std::pow(x,4)*std::pow(y,2) + 255.*std::pow(x,4) + 36.*std::pow(x,3)*std::pow(y,3)
                        + 60.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) + 48.*std::pow(x,2)*std::pow(y,2) 
                        + 60.*std::pow(x,2) + 12.*x*std::pow(y,3) + 14.*x*y + 3.*std::pow(y,4) + 2.*std::pow(y,2) + 2.);
    ip_BAM_res[0] -= 2. * tau9 * (3.*std::pow(x,2) + 1.) * (81.*std::pow(x,6) + 18.*std::pow(x,5)*y 
                        + 63.*std::pow(x,4)*std::pow(y,2) + 120.*std::pow(x,4) + 36.*std::pow(x,3)*std::pow(y,3)
                        + 36.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) + 24.*std::pow(x,2)*std::pow(y,2) 
                        + 30.*std::pow(x,2) + 12.*x*std::pow(y,3) + 10.*x*y + 3.*std::pow(y,4) + std::pow(y,2) + 1. );
    ip_BAM_res[0] -= 2. * tau10 * std::pow(3.*std::pow(x,2) + 1., 2) * (54.*std::pow(x,4) + 12.*std::pow(x,3)*y 
                        + 21.*std::pow(x,2)*std::pow(y,2) + 27.*std::pow(x,2) + 4.*x*y + std::pow(y,2) + 1.);
    ip_BAM_res[0] -= 2. * tau11 * std::pow(3.*std::pow(x,2) + 1., 2) * (27.*std::pow(x,4) + 6.*std::pow(x,3)*y 
                        + 24.*std::pow(x,2) + 2.*x*y + 1.);
    ip_BAM_res[0] += 3. * tau * std::pow(3.*std::pow(x,2) + 1., 2) * (3.*std::pow(x,4) + 2.*std::pow(x,2) 
                        + 3.*std::pow(y,4) + 2.*std::pow(y,2)) / 2.;
    ip_BAM_res[0] += 3. * sigma * std::pow(x,2) * std::pow(3.*std::pow(x,2) + 1., 2) * (3.*std::pow(x,2) + 2.);
    ip_BAM_res[0] += (eta-tau) * std::pow(3.*std::pow(x,2) + 1., 2) * (3.*std::pow(x,4) + 4.*std::pow(x,2) 
                        + 3.*std::pow(y,4) + 4.*std::pow(y,2));
    ip_BAM_res[0] += (kappa-sigma) * std::pow(x,2) * std::pow(3.*std::pow(x,2) + 1., 2) * (3.*std::pow(x,2) + 4.);
    ip_BAM_res[0] += (nu-sigma) * std::pow(x,2) * std::pow(3.*std::pow(x,2) + 1., 2) * (3.*std::pow(x,2) + 4.);

    // R_12 component
    ip_BAM_res[1] = -2. * tau1 * (189.*std::pow(x,6)*std::pow(y,2) + 63.*std::pow(x,6) + 216.*std::pow(x,5)*std::pow(y,3) 
                        + 108.*std::pow(x,5)*y + 405.*std::pow(x,4)*std::pow(y,4) + 279.*std::pow(x,4)*std::pow(y,2) 
                        + 48.*std::pow(x,4) + 378.*std::pow(x,3)*std::pow(y,5) + 324.*std::pow(x,3)*std::pow(y,3) 
                        + 90.*std::pow(x,3)*y + 378.*std::pow(x,2)*std::pow(y,6) + 522.*std::pow(x,2)*std::pow(y,4) 
                        + 189.*std::pow(x,2)*std::pow(y,2) + 19.*std::pow(x,2) + 54.*x*std::pow(y,7) + 180.*x*std::pow(y,5) 
                        + 102.*x*std::pow(y,3) + 20.*x*y + 126.*std::pow(y,6) + 117.*std::pow(y,4) + 31.*std::pow(y,2) + 2.);
    ip_BAM_res[1] -= 2. * tau2 * (3. * std::pow(x, 2) + 1.) * (63.*std::pow(x,4)*std::pow(y,2) + 21.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 24.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) 
                        + 24.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2) + 12.*x*std::pow(y,3) + 8.*x*y
                        + 3.*std::pow(y,4) + std::pow(y,2));
    ip_BAM_res[1] -= 2. * tau3 * (3.*std::pow(x,2) + 1.) * (63.*std::pow(x,4)*std::pow(y,2) + 21.*std::pow(x,4) 
                        + 90.*std::pow(x,3)*std::pow(y,3) + 42.*std::pow(x,3)*y + 90.*std::pow(x,2)*std::pow(y,4) 
                        + 60.*std::pow(x,2)*std::pow(y,2) + 6.*std::pow(x,2) + 36.*x*std::pow(y,5) + 30.*x*std::pow(y,3) 
                        + 10.*x*y + 18.*std::pow(y,4) + 13.*std::pow(y,2) + 1.);
    ip_BAM_res[1] -= 2. * tau4 * (54.*std::pow(x,7)*y + 189.*std::pow(x,6)*std::pow(y,2) + 63.*std::pow(x,6) 
                        + 108.*std::pow(x,5)*std::pow(y,3) + 54.*std::pow(x,5)*y + 135.*std::pow(x,4)*std::pow(y,4) 
                        + 279.*std::pow(x,4)*std::pow(y,2) + 78.*std::pow(x,4) + 108.*std::pow(x,3)*std::pow(y,5) 
                        + 144.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y + 189.*std::pow(x,2)*std::pow(y,6) 
                        + 135.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2) + 22.*std::pow(x,2) 
                        + 72.*x*std::pow(y,5) + 60.*x*std::pow(y,3) + 10.*x*y + 63.*std::pow(y,6) + 30.*std::pow(y,4) 
                        + 6.*std::pow(y,2) + 1.);
    ip_BAM_res[1] -= 2. * tau5 * (3. * std::pow(y, 2) + 1.) * (45.*std::pow(x,4)*std::pow(y,2) + 3.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y + 63.*std::pow(x,2)*std::pow(y,4) 
                        + 24.*std::pow(x,2)*std::pow(y,2) + std::pow(x,2) + 24.*x*std::pow(y,3) + 8.*x*y
                        + 21.*std::pow(y,4) + 3.*std::pow(y,2));
    ip_BAM_res[1] -= 2. * tau7 * (3.*std::pow(x,2) + 1.) * (18.*std::pow(x,5)*y + 63.*std::pow(x,4)*std::pow(y,2) 
                        + 21.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y 
                        + 45.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2) + 21.*std::pow(x,2)
                        + 36.*x*std::pow(y,5) + 30.*x*std::pow(y,3) + 4.*x*y + 15.*std::pow(y,4) + 15.*std::pow(y,2) + 2.);    
    ip_BAM_res[1] -= 2. * tau8 * (3.*std::pow(y,2) + 1.) * (36.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2) 
                        + 15.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y 
                        + 63.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2) + 15.*std::pow(x,2) 
                        + 18.*x*std::pow(y,5) + 30.*x*std::pow(y,3) + 4.*x*y + 21.*std::pow(y,4) + 21.*std::pow(y,2) + 2.);
    ip_BAM_res[1] -= 2. * tau9 * (3.*std::pow(x,2) + 1.) * (18.*std::pow(x,5)*y + 63.*std::pow(x,4)*std::pow(y,2) 
                        + 21.*std::pow(x,4) + 36.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y 
                        + 54.*std::pow(x,2)*std::pow(y,2) + 18.*std::pow(x,2) + 12.*x*std::pow(y,3) + 2.*x*y 
                        + 3.*std::pow(y,2) + 1.);
    ip_BAM_res[1] -= 2. * tau10 * (3.*std::pow(x,2) + 1.) * (54.*std::pow(x,3)*std::pow(y,3) + 18.*std::pow(x,3)*y
                        + 45.*std::pow(x,2)*std::pow(y,4) + 36.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2) 
                        + 36.*x*std::pow(y,5) + 18.*x*std::pow(y,3) + 2.*x*y + 15.*std::pow(y,4) + 12.*std::pow(y,2) + 1.);
    ip_BAM_res[1] -= 2. * tau11 * (3.*std::pow(y,2) + 1.) * (36.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2) 
                        + 15.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y
                        + 63.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2) + 15.*std::pow(x,2) 
                        + 18.*x*std::pow(y,5) + 30.*x*std::pow(y,3) + 4.*x*y + 21.*std::pow(y,4) + 21.*std::pow(y,2) + 2.);
    ip_BAM_res[1] += (kappa-sigma) * (std::pow(x,2) + std::pow(y,2)) * (3.*std::pow(x,2) + 1.) 
                        * std::pow(3.*std::pow(y,2) + 1., 2); // Transposed
    ip_BAM_res[1] += (nu-sigma) * (std::pow(x,2) + std::pow(y,2)) * std::pow(3.*std::pow(x,2) + 1., 2) 
                        * (3.*std::pow(y,2) + 1.); // Transposed

    // R_21 component 
    ip_BAM_res[2] = -2. * tau1 * (54.*std::pow(x,7)*y + 378.*std::pow(x,6)*std::pow(y,2) + 126.*std::pow(x,6) 
                        + 378.*std::pow(x,5)*std::pow(y,3) + 180.*std::pow(x,5)*y + 405.*std::pow(x,4)*std::pow(y,4) 
                        + 522.*std::pow(x,4)*std::pow(y,2) + 117.*std::pow(x,4) + 216.*std::pow(x,3)*std::pow(y,5) 
                        + 324.*std::pow(x,3)*std::pow(y,3) + 102.*std::pow(x,3)*y + 189.*std::pow(x,2)*std::pow(y,6) 
                        + 279.*std::pow(x,2)*std::pow(y,4) + 189.*std::pow(x,2)*std::pow(y,2) + 31.*std::pow(x,2) 
                        + 108.*x*std::pow(y,5) + 90.*x*std::pow(y,3) + 20.*x*y + 63.*std::pow(y,6) + 48.*std::pow(y,4) 
                        + 19.*std::pow(y,2) + 2.);
    ip_BAM_res[2] -= 2. * tau2 * (3. * std::pow(y, 2) + 1.) * (45.*std::pow(x,4)*std::pow(y,2) + 3.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y + 63.*std::pow(x,2)*std::pow(y,4) 
                        + 24.*std::pow(x,2)*std::pow(y,2) + std::pow(x,2) + 24.*x*std::pow(y,3) + 8.*x*y
                        + 21.*std::pow(y,4) + 3.*std::pow(y,2));
    ip_BAM_res[2] -= 2. * tau3 * (3.*std::pow(y,2) + 1.) * (36.*std::pow(x,5)*y + 90.*std::pow(x,4)*std::pow(y,2) 
                        + 18.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y 
                        + 63.*std::pow(x,2)*std::pow(y,4) + 60.*std::pow(x,2)*std::pow(y,2) + 13.*std::pow(x,2) 
                        + 42.*x*std::pow(y,3) + 10.*x*y + 21.*std::pow(y,4) + 6.*std::pow(y,2) + 1.);
    ip_BAM_res[2] -= 2. * tau4 * (189.*std::pow(x,6)*std::pow(y,2) + 63.*std::pow(x,6) + 108.*std::pow(x,5)*std::pow(y,3) 
                        + 72.*std::pow(x,5)*y + 135.*std::pow(x,4)*std::pow(y,4) + 135.*std::pow(x,4)*std::pow(y,2) 
                        + 30.*std::pow(x,4) + 108.*std::pow(x,3)*std::pow(y,5) + 144.*std::pow(x,3)*std::pow(y,3) 
                        + 60.*std::pow(x,3)*y + 189.*std::pow(x,2)*std::pow(y,6) + 279.*std::pow(x,2)*std::pow(y,4) 
                        + 90.*std::pow(x,2)*std::pow(y,2) + 6.*std::pow(x,2) + 54.*x*std::pow(y,7) + 54.*x*std::pow(y,5) 
                        + 30.*x*std::pow(y,3) + 10.*x*y + 63.*std::pow(y,6) + 78.*std::pow(y,4) + 22.*std::pow(y,2) + 1.);
    ip_BAM_res[2] -= 2. * tau5 * (3. * std::pow(x, 2) + 1.) * (63.*std::pow(x,4)*std::pow(y,2) + 21.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 24.*std::pow(x,3)*y + 45.*std::pow(x,2)*std::pow(y,4) 
                        + 24.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2) + 12.*x*std::pow(y,3) + 8.*x*y
                        + 3.*std::pow(y,4) + std::pow(y,2));
    ip_BAM_res[2] -= 2. * tau7 * (3.*std::pow(y,2) + 1.) * (36.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2)
                        + 15.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y 
                        + 63.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2) + 15.*std::pow(x,2)
                        + 18.*x*std::pow(y,5) + 30.*x*std::pow(y,3) + 4.*x*y + 21.*std::pow(y,4) + 21.*std::pow(y,2) + 2.);
    ip_BAM_res[2] -= 2. * tau8 * (3.*std::pow(x,2) + 1.) * (18.*std::pow(x,5)*y + 63.*std::pow(x,4)*std::pow(y,2) 
                        + 21.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y 
                        + 45.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2)+ 21.*std::pow(x,2) 
                        + 36.*x*std::pow(y,5) + 30.*x*std::pow(y,3) + 4.*x*y + 15.*std::pow(y,4) + 15.*std::pow(y,2) + 2.);
    ip_BAM_res[2] -= 2. * tau9 * (3.*std::pow(y,2) + 1.) * (36.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y
                        + 63.*std::pow(x,2)*std::pow(y,4) + 54.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2) 
                        + 18.*x*std::pow(y,5) + 12.*x*std::pow(y,3) + 2.*x*y + 21.*std::pow(y,4) + 18.*std::pow(y,2) + 1.);
    ip_BAM_res[2] -= 2. * tau10 * (3.*std::pow(y,2) + 1.) * (36.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2) 
                        + 15.*std::pow(x,4) + 54.*std::pow(x,3)*std::pow(y,3) + 18.*std::pow(x,3)*y + 3.*std::pow(y,2)
                        + 36.*std::pow(x,2)*std::pow(y,2) + 12.*std::pow(x,2)+ 18.*x*std::pow(y,3) + 2.*x*y + 1.);
    ip_BAM_res[2] -= 2. * tau11 * (3.*std::pow(x,2) + 1.) * (18.*std::pow(x,5)*y + 63.*std::pow(x,4)*std::pow(y,2) 
                        + 21.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y + 15.*std::pow(y,2)
                        + 45.*std::pow(x,2)*std::pow(y,4) + 90.*std::pow(x,2)*std::pow(y,2) + 21.*std::pow(x,2) 
                        + 36.*x*std::pow(y,5) + 30.*x*std::pow(y,3) + 4.*x*y + 15.*std::pow(y,4) + 2.);
    ip_BAM_res[2] += (kappa-sigma) * (std::pow(x,2) + std::pow(y,2)) * std::pow(3.*std::pow(x,2) + 1., 2) 
                        * (3.*std::pow(y,2) + 1.); // Transposed
    ip_BAM_res[2] += (nu-sigma) * (std::pow(x,2) + std::pow(y,2)) * (3.*std::pow(x,2) + 1.) 
                        * std::pow(3.*std::pow(y,2) + 1., 2); // Transposed

    // R_22 component
    ip_BAM_res[3] = -2. * tau1 * (3.*std::pow(y,2) + 1.) * (45.*std::pow(x,4)*std::pow(y,2) + 15.*std::pow(x,4) 
                        + 54.*std::pow(x,3)*std::pow(y,3) + 42.*std::pow(x,3)*y + 54.*std::pow(x,2)*std::pow(y,4) 
                        + 36.*std::pow(x,2)*std::pow(y,2) + 6.*std::pow(x,2) + 108.*x*std::pow(y,5) + 126.*x*std::pow(y,3) 
                        + 38.*x*y + 171.*std::pow(y,6) + 207.*std::pow(y,4) + 56.*std::pow(y,2) + 2.);
    ip_BAM_res[3] -= 2. * tau2 * (3. * std::pow(y, 2) + 1.) * (36.*std::pow(x,5)*y + 90.*std::pow(x,4)*std::pow(y,2) 
                        + 18.*std::pow(x,4) + 90.*std::pow(x,3)*std::pow(y,3) + 30.*std::pow(x,3)*y 
                        + 90.*std::pow(x,2)*std::pow(y,4) + 78.*std::pow(x,2)*std::pow(y,2) + 16.*std::pow(x,2) 
                        + 108.*x*std::pow(y,5) + 150.*x*std::pow(y,3) + 34.*x*y + 171.*std::pow(y,6) + 225.*std::pow(y,4)
                        + 61.*std::pow(y,2) + 3.);
    ip_BAM_res[3] -= 2. * tau3 * std::pow((3.*std::pow(y,2) + 1.),2) * (9.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2) 
                        + 30.*x*std::pow(y,3) + 22.*x*y + 30.*std::pow(y,4) + 25.*std::pow(y,2) + 1.);
    ip_BAM_res[3] -= 2. * tau4 * (3.*std::pow(y,2) + 1.) * (45.*std::pow(x,4)*std::pow(y,2) + 15.*std::pow(x,4) 
                        + 54.*std::pow(x,3)*std::pow(y,3) + 42.*std::pow(x,3)*y + 27.*std::pow(x,2)*std::pow(y,4) 
                        + 18.*std::pow(x,2)*std::pow(y,2) + 3.*std::pow(x,2) + 18.*x*std::pow(y,5) + 30.*x*std::pow(y,3) 
                        + 16.*x*y + 81.*std::pow(y,6) + 102.*std::pow(y,4) + 28.*std::pow(y,2) + 1.);
    ip_BAM_res[3] -= 2. * tau5 * (3. * std::pow(y, 2) + 1.) * (36.*std::pow(x,5)*y + 90.*std::pow(x,4)*std::pow(y,2) 
                        + 30.*std::pow(x,4) + 108.*std::pow(x,3)*std::pow(y,3) + 60.*std::pow(x,3)*y
                        + 90.*std::pow(x,2)*std::pow(y,4) + 78.*std::pow(x,2)*std::pow(y,2) + 16.*std::pow(x,2) 
                        + 54.*x*std::pow(y,5) + 72.*x*std::pow(y,3) + 22.*x*y + 243.*std::pow(y,6) + 237.*std::pow(y,4)
                        + 61.*std::pow(y,2) + 3.);
    ip_BAM_res[3] -= 2. * tau6 * (3.*std::pow(y,2) + 1.) * (36.*std::pow(x,5)*y + 45.*std::pow(x,4)*std::pow(y,2) 
                        + 15.*std::pow(x,4) + 54.*std::pow(x,3)*std::pow(y,3) + 18.*std::pow(x,3)*y 
                        + 36.*std::pow(x,2)*std::pow(y,2) + 12.*std::pow(x,2) + 18.*x*std::pow(y,5) + 30.*x*std::pow(y,3) 
                        + 4.*x*y + 81.*std::pow(y,6) + 99.*std::pow(y,4) + 30.*std::pow(y,2) + 2.);
    ip_BAM_res[3] -= 2. * tau7 * std::pow(3.*std::pow(y,2) + 1., 2) * (6.*x*std::pow(y,3) + 2.*x*y + 27.*std::pow(y,4)
                        + 24.*std::pow(y,2) + 1.);
    ip_BAM_res[3] -= 2. * tau8 * (3.*std::pow(y,2) + 1.) * (45.*std::pow(x,4)*std::pow(y,2) + 3.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y + 126.*std::pow(x,2)*std::pow(y,4) 
                        + 48.*std::pow(x,2)*std::pow(y,2) + 2.*std::pow(x,2) + 54.*x*std::pow(y,5) + 60.*x*std::pow(y,3)
                        + 14.*x*y + 243.*std::pow(y,6) + 255.*std::pow(y,4) + 60.*std::pow(y,2) + 2.);
    ip_BAM_res[3] -= 2. * tau9 * (3.*std::pow(y,2) + 1.) * (45.*std::pow(x,4)*std::pow(y,2) + 3.*std::pow(x,4)
                        + 36.*std::pow(x,3)*std::pow(y,3) + 12.*std::pow(x,3)*y + 63.*std::pow(x,2)*std::pow(y,4) 
                        + 24.*std::pow(x,2)*std::pow(y,2) + std::pow(x,2) + 18.*x*std::pow(y,5) + 36.*x*std::pow(y,3)
                        + 10.*x*y + 81.*std::pow(y,6) + 120.*std::pow(y,4) + 30.*std::pow(y,2) + 1.);
    ip_BAM_res[3] -= 2. * tau10 * std::pow(3.*std::pow(y,2) + 1., 2) * (21.*std::pow(x,2)*std::pow(y,2) + std::pow(x,2)
                        + 12.*x*std::pow(y,3) + 4.*x*y + 54.*std::pow(y,4) + 27.*std::pow(y,2) + 1.);
    ip_BAM_res[3] -= 2. * tau11 * std::pow(3.*std::pow(y,2) + 1., 2) * (6.*x*std::pow(y,3) + 2.*x*y + 27.*std::pow(y,4)
                        + 24.*std::pow(y,2) + 1.);
    ip_BAM_res[3] += 3. * tau * std::pow(3.*std::pow(y,2) + 1., 2) *(3.*std::pow(x,4) + 2.*std::pow(x,2) 
                        + 3.*std::pow(y,4) + 2.*std::pow(y,2)) / 2.;
    ip_BAM_res[3] += 3. * sigma * std::pow(y,2) * std::pow(3.*std::pow(y,2) + 1., 2) * (3.*std::pow(y,2) + 2.);
    ip_BAM_res[3] += (eta-tau) * std::pow(3.*std::pow(y,2) + 1., 2) * (3.*std::pow(x,4) + 4.*std::pow(x,2) 
                        + 3.*std::pow(y,4) + 4.*std::pow(y,2));
    ip_BAM_res[3] += (kappa-sigma) * std::pow(y,2) * std::pow(3.*std::pow(y,2) + 1., 2) * (3.*std::pow(y,2) + 4.);
    ip_BAM_res[3] += (nu-sigma) * std::pow(y,2) * std::pow(3.*std::pow(y,2) + 1., 2) * (3.*std::pow(y,2) + 4.);

    return std::move(ip_BAM_res);
}

void ComputeExactFiniteDeformationBAMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                                MicromorphicMaterial& MicroMat, mfem::Vector& BAM_residual)
{
    int NE = fespaces[1]->GetNE();
    int dim = fespaces[1]->GetMesh()->SpaceDimension();
    mfem::Vector N, ip_res(dim*dim);
    mfem::Array<int> phi_vdofs;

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

            ip_res = ComputeIntPointBAMResidual(Tr, int_point, MicroMat);

            for (int i=0; i<dof; i++)
            {
                BAM_residual[phi_vdofs[i]] += int_point.weight * Tr->Weight() * N[i] * ip_res[0];
                BAM_residual[phi_vdofs[i+dof]] += int_point.weight * Tr->Weight() * N[i] * ip_res[1];
                BAM_residual[phi_vdofs[i+2*dof]] += int_point.weight * Tr->Weight() * N[i] * ip_res[2];
                BAM_residual[phi_vdofs[i+3*dof]] += int_point.weight * Tr->Weight() * N[i] * ip_res[3];
            }
        }
    }
}
