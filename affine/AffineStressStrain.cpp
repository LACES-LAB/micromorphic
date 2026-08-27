#include "AffineStressStrain.hpp"

void CalcDisplacementGradient(const mfem::GridFunction& u, mfem::GridFunction& grad_u)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u and grad_u are defined on the same mesh.
    MFEM_VERIFY(NE == grad_u.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == grad_u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx;
    mfem::Array<int> vdofs;
    
    grad_u = 0.;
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

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int k=0; k<dof; k++)
                    {
                        grad_u[el+(dim*i+j)*NE] += int_point.weight * dNdx(k,j) * u[vdofs[k+i*dof]];
                    }
                }
            }
        }
    }
}

void CalcGreenLagrangeStrain(const mfem::GridFunction& u, mfem::GridFunction& E)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    mfem::DenseMatrix dNdeta, dNdx, F(dim), E_(dim);
    mfem::Array<int> vdofs;

    E = 0.;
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
            
            F = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E_(i,j) -= 1.;}
                    E_(i,j) /= 2.;
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    E[el+(dim*i+j)*NE] += E_(i,j) * int_point.weight;
                }
            }
        }
    }
}

void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress)
{       
    int NE = sigma.FESpace()->GetNE();
    int dim = sigma.FESpace()->GetMesh()->SpaceDimension();

    double InnerProd, AvgTr;
    
    VMStress = 0.;
    for (int el=0; el<NE; el++)
    {
        InnerProd = 0., 
        AvgTr = 0.;
        for (int k=0; k<dim; k++)
        {
            AvgTr += sigma[NE*(dim*k+k)+el]/dim;
        }
        for (int k=0; k<dim; k++)
        {
            sigma[NE*(dim*k+k)+el] -= AvgTr;
        }
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                InnerProd += std::pow(sigma[NE*(dim*i+j)+el], 2);
            }
        }
        VMStress[el] = std::sqrt(3./2.*InnerProd);
    }
}

void CalcAffineIsotropicPK2Stress(const mfem::GridFunction& u, const AffineIsotropicMaterial& material, 
                                    mfem::GridFunction& S)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();
    
    double lambda, mu;
    mfem::DenseMatrix F(dim), S_(dim), E(dim), dNdeta, dNdx;
    mfem::Array<int> vdofs;
    
    S = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);

            F = 0.; S_ = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E(i,j) -= 1.;}
                    E(i,j) /= 2.;
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S_(i,j) += 2. * mu * E(i,j);
                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S_(i,j) += lambda * E(k,k);
                        }
                    }
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S[NE*(dim*i+j) + el] += S_(i,j) * int_point.weight;
                }
            }
        }
    }
}

void CalcAffineIsotropicPK1Stress(const mfem::GridFunction& u, const AffineIsotropicMaterial& material, 
                                    mfem::GridFunction& P)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();
    
    double lambda, mu;
    mfem::DenseMatrix F(dim), S(dim), E(dim), dNdeta, dNdx, P_(dim);
    mfem::Array<int> vdofs;
    
    P = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);

            F = 0.; S = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E(i,j) -= 1.;}
                    E(i,j) /= 2.;
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) += 2. * mu * E(i,j);
                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S(i,j) += lambda * E(k,k);
                        }
                    }
                }
            }

            mfem::MultABt(S, F, P_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    P[NE*(dim*i+j) + el] += P_(i,j) * int_point.weight;
                }
            }
        }
    }
}

void CalcAffineIsotropicCauchyStress(const mfem::GridFunction& u, const AffineIsotropicMaterial& material, 
                                        mfem::GridFunction& sigma)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();
    
    double lambda, mu, J;
    mfem::DenseMatrix F(dim), S(dim), E(dim), dNdeta, dNdx, P(dim), sigma_(dim);
    mfem::Array<int> vdofs;
    
    sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);

            F = 0.; S = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E(i,j) -= 1.;}
                    E(i,j) /= 2.;
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) += 2. * mu * E(i,j);
                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S(i,j) += lambda * E(k,k);
                        }
                    }
                }
            }

            J = F.Det();
            mfem::MultABt(S, F, P);
            mfem::Mult(F, P, sigma_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    sigma[NE*(dim*i+j) + el] += sigma_(i,j) * int_point.weight / J;
                }
            }
        }
    }
}

double GetAffineIsotropicHelmholtzEnergy(const mfem::GridFunction& u, const AffineIsotropicMaterial& material)
{
    int NE = u.FESpace()->GetNE(); 
    int dim = u.FESpace()->GetMesh()->SpaceDimension();
    
    double lambda, mu;
    double ip_free_energy, total_free_energy = 0.;
    mfem::DenseMatrix F(dim), E(dim), dNdeta_u, dNdx_u;
    mfem::Array<int> u_vdofs;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof_u = FE->GetDof();

        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);
        u_vdofs.SetSize(dim*dof_u);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            
            FE->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);

            F = 0.;
            
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }

                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            ip_free_energy = 0.;
            for (int k=0; k<dim; k++)
            {
                for (int l=0; l<dim; l++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            ip_free_energy += E(k,l) * lambda*(k==l)*(m==n) * E(m,n) / 2.;
                            ip_free_energy += E(k,l) * mu*((k==m)*(l==n) + (k==n)*(l==m)) * E(m,n) / 2.;
                        }
                    }
                }
            }
            total_free_energy += ip_free_energy * int_point.weight * Tr->Weight();
        }
    }

    return total_free_energy;
}           

template<int dim>
void CalcAffineFungPK2Stress(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& S)
{
    int NE = u.FESpace()->GetNE();

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21;
    double Lambda;

    mfem::DenseMatrix F(dim), E(dim), S_(dim), dNdeta, dNdx;
    mfem::Array<int> vdofs;
    
    S = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            a = material.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = material.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = material.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = material.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = material.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = material.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = material.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = material.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = material.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = material.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = material.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = material.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = material.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = material.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = material.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = material.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; S_ = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E(i,j) -= 1.;}
                    E(i,j) /= 2.;
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);

                S_(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1))*std::exp(Lambda);
                S_(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                S_(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                S_(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);
                Lambda += 2.*A7*E(0,1)*E(2,2);
                Lambda += 2.*A8*E(0,1)*E(1,2);
                Lambda += 2.*A9*E(0,1)*E(0,2);
                Lambda += A10*std::pow(E(2,2), 2);
                Lambda += 2.*A11*E(0,0)*E(2,2);
                Lambda += 2.*A12*E(1,1)*E(2,2);
                Lambda += A13*std::pow(E(0,2), 2);
                Lambda += 2.*A14*E(0,2)*E(0,0);
                Lambda += 2.*A15*E(0,2)*E(1,1);
                Lambda += 2.*A16*E(0,2)*E(2,2);
                Lambda += 2.*A17*E(0,2)*E(1,2);
                Lambda += A18*std::pow(E(1,2), 2);
                Lambda += 2.*A19*E(1,2)*E(0,0);
                Lambda += 2.*A20*E(1,2)*E(1,1);
                Lambda += 2.*A21*E(1,2)*E(2,2);

                S_(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1) + A11*E(2,2) + A14*E(0,2) + A19*E(1,2))*std::exp(Lambda);
                S_(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                S_(0,2) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                S_(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                S_(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1) + A12*E(2,2) + A15*E(0,2) + A20*E(1,2))*std::exp(Lambda);
                S_(1,2) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                S_(2,0) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                S_(2,1) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                S_(2,2) += a*(A7*E(0,1) + A10*E(2,2) + A11*E(0,0) + A12*E(1,1) + A16*E(0,2) + A12*E(2,3))*std::exp(Lambda);                
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S[NE*(dim*i+j) + el] += S_(i,j) * int_point.weight;
                }
            }
        }
    }    
}

// Explicit instantiations for 2-D and 3-D
template void CalcAffineFungPK2Stress<2>(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& S);
template void CalcAffineFungPK2Stress<3>(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& S);

template<int dim>
void CalcAffineFungPK1Stress(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& P)
{
    int NE = u.FESpace()->GetNE();
    
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21;
    double Lambda;

    mfem::DenseMatrix F(dim), E(dim), S(dim), dNdeta, dNdx, P_(dim);
    mfem::Array<int> vdofs;
    
    P = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);
        
        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            a = material.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = material.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = material.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = material.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = material.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = material.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = material.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = material.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = material.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = material.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = material.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = material.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = material.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = material.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = material.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = material.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; S = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E(i,j) -= 1.;}
                    E(i,j) /= 2.;
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);

                S(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1))*std::exp(Lambda);
                S(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                S(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                S(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);
                Lambda += 2.*A7*E(0,1)*E(2,2);
                Lambda += 2.*A8*E(0,1)*E(1,2);
                Lambda += 2.*A9*E(0,1)*E(0,2);
                Lambda += A10*std::pow(E(2,2), 2);
                Lambda += 2.*A11*E(0,0)*E(2,2);
                Lambda += 2.*A12*E(1,1)*E(2,2);
                Lambda += A13*std::pow(E(0,2), 2);
                Lambda += 2.*A14*E(0,2)*E(0,0);
                Lambda += 2.*A15*E(0,2)*E(1,1);
                Lambda += 2.*A16*E(0,2)*E(2,2);
                Lambda += 2.*A17*E(0,2)*E(1,2);
                Lambda += A18*std::pow(E(1,2), 2);
                Lambda += 2.*A19*E(1,2)*E(0,0);
                Lambda += 2.*A20*E(1,2)*E(1,1);
                Lambda += 2.*A21*E(1,2)*E(2,2);

                S(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1) + A11*E(2,2) + A14*E(0,2) + A19*E(1,2))*std::exp(Lambda);
                S(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                S(0,2) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                S(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                S(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1) + A12*E(2,2) + A15*E(0,2) + A20*E(1,2))*std::exp(Lambda);
                S(1,2) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                S(2,0) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                S(2,1) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                S(2,2) += a*(A7*E(0,1) + A10*E(2,2) + A11*E(0,0) + A12*E(1,1) + A16*E(0,2) + A12*E(2,3))*std::exp(Lambda);                
            }

            mfem::MultABt(S, F, P_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    P[NE*(dim*i+j) + el] += P_(i,j) * int_point.weight;
                }
            }
        }
    }    
}

// Explicit instantiations for 2-D and 3-D
template void CalcAffineFungPK1Stress<2>(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& P);
template void CalcAffineFungPK1Stress<3>(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& P);

template<int dim>
void CalcAffineFungCauchyStress(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& sigma)
{
    int NE = u.FESpace()->GetNE();
    
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21;
    double Lambda, J;

    mfem::DenseMatrix F(dim), E(dim), S(dim), dNdeta, dNdx, P(dim), sigma_(dim);
    mfem::Array<int> vdofs;
    
    sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            a = material.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = material.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = material.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = material.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = material.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = material.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = material.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = material.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = material.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = material.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = material.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = material.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = material.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = material.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = material.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = material.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; S = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E(i,j) -= 1.;}
                    E(i,j) /= 2.;
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);

                S(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1))*std::exp(Lambda);
                S(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                S(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                S(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);
                Lambda += 2.*A7*E(0,1)*E(2,2);
                Lambda += 2.*A8*E(0,1)*E(1,2);
                Lambda += 2.*A9*E(0,1)*E(0,2);
                Lambda += A10*std::pow(E(2,2), 2);
                Lambda += 2.*A11*E(0,0)*E(2,2);
                Lambda += 2.*A12*E(1,1)*E(2,2);
                Lambda += A13*std::pow(E(0,2), 2);
                Lambda += 2.*A14*E(0,2)*E(0,0);
                Lambda += 2.*A15*E(0,2)*E(1,1);
                Lambda += 2.*A16*E(0,2)*E(2,2);
                Lambda += 2.*A17*E(0,2)*E(1,2);
                Lambda += A18*std::pow(E(1,2), 2);
                Lambda += 2.*A19*E(1,2)*E(0,0);
                Lambda += 2.*A20*E(1,2)*E(1,1);
                Lambda += 2.*A21*E(1,2)*E(2,2);

                S(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1) + A11*E(2,2) + A14*E(0,2) + A19*E(1,2))*std::exp(Lambda);
                S(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                S(0,2) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                S(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                S(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1) + A12*E(2,2) + A15*E(0,2) + A20*E(1,2))*std::exp(Lambda);
                S(1,2) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                S(2,0) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                S(2,1) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                S(2,2) += a*(A7*E(0,1) + A10*E(2,2) + A11*E(0,0) + A12*E(1,1) + A16*E(0,2) + A12*E(2,3))*std::exp(Lambda);                
            }

            J = F.Det();
            mfem::MultABt(S, F, P);
            mfem::Mult(F, P, sigma_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    sigma[NE*(dim*i+j) + el] += sigma_(i,j) * int_point.weight / J;
                }
            }
        }
    }    
}

// Explicit instantiations for 2-D and 3-D
template void CalcAffineFungCauchyStress<2>(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& sigma);
template void CalcAffineFungCauchyStress<3>(const mfem::GridFunction& u, const AffineFungMaterial& material, mfem::GridFunction& sigma);

template<int dim>
double GetAffineFungHelmholtzEnergy(const mfem::GridFunction& u, const AffineFungMaterial& material)
{
    int NE = u.FESpace()->GetNE();
    
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21;
    double Lambda, free_energy = 0.;

    mfem::DenseMatrix F(dim), E(dim), dNdeta, dNdx;
    mfem::Array<int> vdofs;
    
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            a = material.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = material.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = material.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = material.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = material.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = material.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = material.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = material.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = material.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = material.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = material.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = material.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = material.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = material.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = material.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = material.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof; A++) {F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];}
                    if (i == j) {F(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {E(i,j) -= 1.;}
                    E(i,j) /= 2.;
                }
            } 

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E(0,0), 2);
                Lambda += A2*std::pow(E(1,1), 2);
                Lambda += 2.*A3*E(0,0)*E(1,1);
                Lambda += A4*std::pow(E(0,1), 2);
                Lambda += 2.*A5*E(0,1)*E(0,0);
                Lambda += 2.*A6*E(0,1)*E(1,1);
                Lambda += 2.*A7*E(0,1)*E(2,2);
                Lambda += 2.*A8*E(0,1)*E(1,2);
                Lambda += 2.*A9*E(0,1)*E(0,2);
                Lambda += A10*std::pow(E(2,2), 2);
                Lambda += 2.*A11*E(0,0)*E(2,2);
                Lambda += 2.*A12*E(1,1)*E(2,2);
                Lambda += A13*std::pow(E(0,2), 2);
                Lambda += 2.*A14*E(0,2)*E(0,0);
                Lambda += 2.*A15*E(0,2)*E(1,1);
                Lambda += 2.*A16*E(0,2)*E(2,2);
                Lambda += 2.*A17*E(0,2)*E(1,2);
                Lambda += A18*std::pow(E(1,2), 2);
                Lambda += 2.*A19*E(1,2)*E(0,0);
                Lambda += 2.*A20*E(1,2)*E(1,1);
                Lambda += 2.*A21*E(1,2)*E(2,2);
            }

            free_energy += (a/2.) * (std::exp(Lambda) - 1.) * int_point.weight * Tr->Weight();
        }
    }

    return free_energy;
}

// Explicit instantiations for 2-D and 3-D
template double GetAffineFungHelmholtzEnergy<2>(const mfem::GridFunction& u, const AffineFungMaterial& material);
template double GetAffineFungHelmholtzEnergy<3>(const mfem::GridFunction& u, const AffineFungMaterial& material);
