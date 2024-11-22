#include "mfem.hpp"
#include <cmath>

/*
This file contains functions for method of manufactured 
solutions for micromorphic elasticity in 2-D

u_i = [x^3, y^3]

and

phi_ij = [[x^2, x^2 + y^2],
          [x^2 + y^2, y^2]]
*/

void ComputeExactDisp(mfem::GridFunction &u_exact)
{
    int NE = u_exact.FESpace()->GetNE();
    int dim = u_exact.FESpace()->GetMesh()->SpaceDimension();
    int dof;
    mfem::Array<int> u_vdofs;
    mfem::DenseMatrix NodeCoordinates;

    u_exact = 0.0;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u_exact.FESpace()->GetFE(el);
        dof = FE->GetDof();
        
        NodeCoordinates.SetSize(dim, dof);
        NodeCoordinates = 0.0;
        
        mfem::ElementTransformation *Tr = u_exact.FESpace()->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, NodeCoordinates);

        u_vdofs.SetSize(dim*dof);
        u_exact.FESpace()->GetElementVDofs(el, u_vdofs);

        for(int jj=0; jj<dof; jj++)
        { 
            u_exact[u_vdofs[jj]] = std::pow(NodeCoordinates(0,jj), 3);
            u_exact[u_vdofs[jj+dof]] = std::pow(NodeCoordinates(1,jj), 3);
        }
    }
}

void ComputeExactMicroDispGrad(mfem::GridFunction &phi_exact)
{
    int NE = phi_exact.FESpace()->GetNE();
    int dim = phi_exact.FESpace()->GetMesh()->SpaceDimension();
    int dof;
    mfem::Array<int> phi_vdofs;
    mfem::DenseMatrix NodeCoordinates;

    phi_exact = 0.0;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = phi_exact.FESpace()->GetFE(el);
        dof = FE->GetDof();
        
        NodeCoordinates.SetSize(dim, dof);
        NodeCoordinates = 0.0;
        
        mfem::ElementTransformation *Tr = phi_exact.FESpace()->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, NodeCoordinates);

        phi_vdofs.SetSize(dim*dim*dof);
        phi_exact.FESpace()->GetElementVDofs(el, phi_vdofs);

        for(int jj=0; jj<dof; jj++)
        {
            phi_exact[phi_vdofs[jj]] = std::pow(NodeCoordinates(0,jj), 2);
            phi_exact[phi_vdofs[jj+dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(1,jj), 2);
            phi_exact[phi_vdofs[jj+2*dof]] = std::pow(NodeCoordinates(0,jj), 2) + std::pow(NodeCoordinates(1,jj), 2);
            phi_exact[phi_vdofs[jj+3*dof]] = std::pow(NodeCoordinates(1,jj), 2);
        }
    }
}

void PopulateDispBoundaryVals(mfem::GridFunction &u_exact, mfem::Array<int> &bc_dof_list_u, mfem::Vector &x_u)
{
    for(int ii=0; ii<bc_dof_list_u.Size(); ii++)
    {
        x_u[bc_dof_list_u[ii]] = u_exact[bc_dof_list_u[ii]];
    }
}

void PopulateMicroDefBoundaryVals(mfem::GridFunction &phi_exact, mfem::Array<int> &bc_dof_list_phi, mfem::Vector &x_phi)
{
    for(int ii=0; ii<bc_dof_list_phi.Size(); ii++)
    {    
        x_phi[bc_dof_list_phi[ii]] = phi_exact[bc_dof_list_phi[ii]];
    }
}

double ComputeFx(double x, double y, double Lambda, double Mu, 
                    double b_1, double b_2, double b_3, double g_1, double g_2)
{
    double Fx = 6.*x*(2.*Mu + b_2 + 4.*g_2 + b_3 + Lambda + b_1 + 2.*g_1);
    Fx -= (2.*x + 2.*y)*(b_2 + 2.*g_2 + b_3);
    Fx -= 2.*x*(b_1 + g_1);
    return Fx;
}
double ComputeFy(double x, double y, double Lambda, double Mu, 
                    double b_1, double b_2, double b_3, double g_1, double g_2)
{
    double Fy = 6.*y*(2.*Mu + b_2 + 4.*g_2 + b_3 + Lambda + b_1 + 2.*g_1);
    Fy -= (2.*x + 2.*y)*(b_2 + 2.*g_2 + b_3);
    Fy -= 2.*y*(b_1 + g_1);
    return Fy;
}

void PopulateF(mfem::FiniteElementSpace *u_space, double Lambda, double Mu, 
                double b_1, double b_2, double b_3, double g_1, double g_2, mfem::Vector &b)
{
    int NE = u_space->GetNE();
    int dim = u_space->GetMesh()->SpaceDimension();
    mfem::Vector ipc(dim), N;
    mfem::Array<int> u_vdofs;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u_space->GetFE(el);

        int dof = FE->GetDof();
        N.SetSize(dof);
        u_vdofs.SetSize(dim*dof);
        u_space->GetElementVDofs(el,u_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u_space->GetElementTransformation(el);

        for(int ip = 0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);

            Tr->SetIntPoint(&int_point);
            FE->CalcShape(int_point, N);
            Tr->Transform(int_point, ipc);
            
            double Fx = ComputeFx(ipc(0), ipc(1), Lambda, Mu, b_1, b_2, b_3, g_1, g_2);
            double Fy = ComputeFy(ipc(0), ipc(1), Lambda, Mu, b_1, b_2, b_3, g_1, g_2);
            
            for(int kk=0; kk<dof; kk++)
            {
                b[u_vdofs[kk]] -= int_point.weight * Tr->Weight() * N(kk) * Fx;
                b[u_vdofs[kk+dof]] -= int_point.weight * Tr->Weight() * N(kk) * Fy; 
            }
        }
    }
}

double ComputeMxx(double x, double y, double b_1, double b_2, double b_3, double g_1, double g_2, 
                    double A_1, double A_2, double A_3, double A_4, double A_5, double A_8, 
                    double A_10, double A_11, double A_13, double A_14, double A_15)
{
    double Mxx = 6.*(A_1 + A_2) + 4.*A_3 + 2.*A_4;
    Mxx += 4.*(A_5 + A_11) + 2.*(A_8 + A_10);
    Mxx += 2.*(A_13 + A_14 + A_15) + 2.*std::pow(x,2)*b_2;
    Mxx += std::pow(x,2)*(2.*b_3 + 6.*g_2) + (std::pow(x,2) + std::pow(y,2))*(3.*g_1 + 2.*b_1);
    return Mxx;
}

double ComputeMxy(double x, double y, double b_1, double b_2, double b_3, double A_1, 
                    double A_2, double A_3, double A_4, double A_5, double A_8, 
                    double A_10, double A_11, double A_13, double A_14, double A_15)
{
    double Mxy = 2.*A_4;
    Mxy += 4.*(A_5 + A_10 + A_11) + 2.*A_8;
    Mxy += 2.*(A_13 + A_15) + 4.*A_14 - (std::pow(x,2) + std::pow(y,2))*b_2;
    Mxy -= (std::pow(x,2) + std::pow(y,2))*b_3;
    return Mxy;
}

double ComputeMyy(double x, double y, double b_1, double b_2, double b_3, double g_1, double g_2, 
                    double A_1, double A_2, double A_3, double A_4, double A_5, double A_8, 
                    double A_10, double A_11, double A_13, double A_14, double A_15)
{
    double Myy = 6.*(A_1 + A_2) + 4.*A_3 + 2.*A_4;
    Myy += 4.*(A_5 + A_11) + 2.*(A_8 + A_10);
    Myy += 2.*(A_13 + A_14 + A_15) + 2.*std::pow(y,2)*b_2;
    Myy += std::pow(y,2)*(2.*b_3 + 6.*g_2) + (std::pow(x,2) + std::pow(y,2))*(3.*g_1 + 2.*b_1);
    return Myy;
}

void PopulateM(mfem::FiniteElementSpace *phi_space, double b_1, double b_2, double b_3, double g_1, 
                double g_2, double A_1, double A_2, double A_3, double A_4, double A_5, double A_8, 
                double A_10, double A_11, double A_13, double A_14, double A_15, mfem::Vector &b)
{
    int NE = phi_space->GetNE();
    int dim = phi_space->GetMesh()->SpaceDimension();
    mfem::Vector ipc(dim), N;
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

        for(int ip = 0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE->CalcShape(int_point, N);
            Tr->Transform(int_point, ipc);

            double Mxx = ComputeMxx(ipc(0), ipc(1), b_1, b_2, b_3, g_1, g_2, A_1, A_2, 
                                    A_3, A_4, A_5, A_8, A_10, A_11, A_13, A_14, A_15);
            double Mxy = ComputeMxy(ipc(0), ipc(1), b_1, b_2, b_3, A_1, A_2, A_3, A_4, 
                                    A_5, A_8, A_10, A_11, A_13, A_14, A_15);
            double Myy = ComputeMyy(ipc(0), ipc(1), b_1, b_2, b_3, g_1, g_2, A_1, A_2, 
                                    A_3, A_4, A_5, A_8, A_10, A_11, A_13, A_14, A_15);
            
            for(int kk=0; kk<dof;kk++)
            {
                b[phi_vdofs[kk]] -= int_point.weight * Tr->Weight() * N(kk) * Mxx;
                b[phi_vdofs[kk+dof]] -= int_point.weight * Tr->Weight() * N(kk) * Mxy;
                b[phi_vdofs[kk+2*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Mxy;
                b[phi_vdofs[kk+3*dof]] -= int_point.weight * Tr->Weight() * N(kk) * Myy;
            }
        }
    }
}
