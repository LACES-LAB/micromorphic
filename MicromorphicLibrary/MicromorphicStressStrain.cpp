#include "MicromorphicStressStrain.hpp"

void CalcStrain(const mfem::GridFunction& u, mfem::GridFunction& eps)
{// Check that u and eps are defined on the same mesh.
    MFEM_VERIFY(u.FESpace()->GetNE() == eps.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(u.FESpace()->GetMesh()->SpaceDimension() == eps.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Array<int> vdofs;
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();
    eps = 0.;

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
                    for(int A=0; A<dof; A++)
                    {
                        eps[el+(dim*ii+jj)*NE] += int_point.weight * dNdx(A,jj) * u[vdofs[A+ii*dof]] / 2.;
                        eps[el+(dim*ii+jj)*NE] += int_point.weight * dNdx(A,ii) * u[vdofs[A+jj*dof]] / 2.;
                    }
                }
            }
        }
    }
}

void CalcCoupleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, mfem::GridFunction& e)
{// Check that u, phi, and e are defined on the same mesh.
    MFEM_VERIFY(u.FESpace()->GetNE() == phi.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(u.FESpace()->GetMesh()->SpaceDimension() == phi.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(u.FESpace()->GetNE() == e.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(u.FESpace()->GetMesh()->SpaceDimension() == e.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Vector N;
    mfem::Array<int> u_vdofs, phi_vdofs;
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();
    e = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int dof_u = FE_u->GetDof();
        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int dof_phi = FE_phi->GetDof();

        dNdeta.SetSize(dof_u, dim);
        dNdx.SetSize(dof_u, dim);
        N.SetSize(dof_phi);
        
        u_vdofs.SetSize(dim*dof_u);
        u.FESpace()->GetElementVDofs(el,u_vdofs);

        phi_vdofs.SetSize(dim*dim*dof_phi);
        phi.FESpace()->GetElementVDofs(el,phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);
            FE_phi->CalcShape(int_point, N);
            
            for(int ii=0; ii<dim; ii++)
            {
                for(int jj=0; jj<dim; jj++)
                {
                    for(int A=0; A<dof_u; A++)
                    {
                        e[el+(dim*ii+jj)*NE] += int_point.weight * dNdx(A,jj) * u[u_vdofs[A+ii*dof_u]];
                    }
                    for(int A=0; A<dof_phi; A++)
                    {
                        e[el+(dim*ii+jj)*NE] -= int_point.weight * N(A) * phi[phi_vdofs[A+(dim*ii+jj)*dof_phi]];
                    }
                }
            }
        }
    }
}

void CalcMicroStrain(const mfem::GridFunction& phi, mfem::GridFunction& K)
{// Check that phi and K are defined on the same mesh.
    MFEM_VERIFY(phi.FESpace()->GetNE() == K.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(phi.FESpace()->GetMesh()->SpaceDimension() == K.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");
    
    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Array<int> vdofs;
    int NE = phi.FESpace()->GetNE();
    int dim = phi.FESpace()->GetMesh()->SpaceDimension();
    K = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = phi.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        
        vdofs.SetSize(dim*dim*dof);
        phi.FESpace()->GetElementVDofs(el,vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = phi.FESpace()->GetElementTransformation(el);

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
                    for(int kk=0; kk<dim; kk++)
                    {
                        for(int A=0; A<dof; A++)
                        {
                            int idx_K = dim*dim*ii+dim*jj+kk;
                            int idx_phi = dim*ii+jj;
                            K[el+idx_K*NE] += int_point.weight * dNdx(A,kk) * phi[vdofs[A+idx_phi*dof]];
                        }
                    }
                }
            }
        }
    }
}

void CalcCauchyStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, mfem::Coefficient& Lambda, mfem::Coefficient& Mu, 
                        mfem::Coefficient& g_1, mfem::Coefficient& g_2, mfem::GridFunction& sigma)
{// Check that eps, e, and sigma are defined on the same mesh
    MFEM_VERIFY(eps.FESpace()->GetNE() == e.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(eps.FESpace()->GetMesh()->SpaceDimension() == e.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(eps.FESpace()->GetNE() == sigma.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(eps.FESpace()->GetMesh()->SpaceDimension() == sigma.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");
    
    int NE = sigma.FESpace()->GetNE();
    int dim = sigma.FESpace()->GetMesh()->SpaceDimension();
    sigma = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = sigma.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = sigma.FESpace()->GetElementTransformation(el);

        double eps_trace = 0.;
        double e_trace = 0.;

        for(int kk=0; kk<dim; kk++)
        {
            int idx_kk = NE*(dim*kk+kk)+el;
            eps_trace += eps[idx_kk];
            e_trace += e[idx_kk]; 
        }

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            double Lambda_val = Lambda.Eval(*Tr, int_point) * int_point.weight;
            double Mu_val = Mu.Eval(*Tr, int_point) * int_point.weight;
            double g_1_val = g_1.Eval(*Tr, int_point) * int_point.weight;
            double g_2_val = g_2.Eval(*Tr, int_point) * int_point.weight;

            for(int ii=0; ii<dim; ii++)
            {
                for(int jj=0; jj<dim; jj++)
                {
                    int idx_ij = NE*(dim*ii+jj) + el;
                    int idx_ji = NE*(dim*jj+ii) + el;
                    
                    sigma[idx_ij] += 2. * Mu_val * eps[idx_ij];
                    sigma[idx_ij] += g_1_val * (e[idx_ij] + e[idx_ji]);
                    if(ii == jj)
                    {
                        sigma[idx_ij] += Lambda_val * eps_trace;
                        sigma[idx_ij] += g_1_val * e_trace;
                    }
                }
            }
        }
    }
}

void CalcCauchyStress(const mfem::GridFunction& eps, mfem::Coefficient& Mu, mfem::Coefficient& Lambda, 
                       mfem::GridFunction& sigma)
{// Check that eps and sigma are defined on the same mesh.
    MFEM_VERIFY(eps.FESpace()->GetNE() == sigma.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(eps.FESpace()->GetMesh()->SpaceDimension() == sigma.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");

    int NE = eps.FESpace()->GetNE();
    int dim = eps.FESpace()->GetMesh()->SpaceDimension();
    sigma = 0.;

    for (int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = eps.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = eps.FESpace()->GetElementTransformation(el);

        // Evaluate trace of the strain
        double eps_trace = 0.;
        for (int kk=0; kk<dim; kk++) {eps_trace += eps[NE*(dim*kk+kk)+el];}

        // Sum over the integration points (allows material properties to vary)
        for (int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            double Mu_val = Mu.Eval(*Tr, int_point) * int_point.weight;
            double Lambda_val = Lambda.Eval(*Tr, int_point) * int_point.weight;

            for (int ii=0; ii<dim; ii++)
            {
                for (int jj=0; jj<dim; jj++)
                {
                    int idx_ij = NE*(dim*ii+jj) + el;
                    sigma[idx_ij] += 2. * Mu_val * eps[idx_ij];
                    if (ii == jj)
                    {
                        sigma[idx_ij] += Lambda_val*eps_trace;
                    }
                }
            }
        }
    }
}

void CalcCoupleStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, mfem::Coefficient& b_1, mfem::Coefficient& b_2, 
                        mfem::Coefficient& b_3, mfem::Coefficient& g_1, mfem::Coefficient& g_2, mfem::GridFunction& s)
{// Check that eps, e, and s are defined on the same mesh.
    MFEM_VERIFY(eps.FESpace()->GetNE() == e.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(eps.FESpace()->GetMesh()->SpaceDimension() == e.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(eps.FESpace()->GetNE() == s.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(eps.FESpace()->GetMesh()->SpaceDimension() == s.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");
    
    int NE = s.FESpace()->GetNE();
    int dim = s.FESpace()->GetMesh()->SpaceDimension();
    s = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = s.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = s.FESpace()->GetElementTransformation(el);

        double eps_trace = 0.;
        double e_trace = 0.;

        for(int kk=0; kk<dim; kk++)
        {
            int idx_kk = NE*(dim*kk+kk)+el;
            eps_trace += eps[idx_kk];
            e_trace += e[idx_kk]; 
        }

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            double b_1_val = b_1.Eval(*Tr, int_point) * int_point.weight;
            double b_2_val = b_2.Eval(*Tr, int_point) * int_point.weight;
            double b_3_val = b_3.Eval(*Tr, int_point) * int_point.weight;
            double g_1_val = g_1.Eval(*Tr, int_point) * int_point.weight;
            double g_2_val = g_2.Eval(*Tr, int_point) * int_point.weight;

            for(int ii=0; ii<dim; ii++)
            {
                for(int jj=0; jj<dim; jj++)
                {
                    int idx_ij = NE*(dim*ii+jj) + el;
                    
                    s[idx_ij] += b_2_val * e[idx_ij]; 
                    s[idx_ij] += b_3_val * e[NE*(dim*jj+ii)+el];
                    s[idx_ij] += 2. * g_2_val * eps[idx_ij];
    
                    if(ii == jj)
                    {
                        s[idx_ij] += b_1_val * e_trace;
                        s[idx_ij] += g_1_val * eps_trace;
                    }
                }
            }
        }
    }
}

void CalcMicroStress(const mfem::GridFunction& K, mfem::Coefficient& A_1, mfem::Coefficient& A_2, mfem::Coefficient& A_3,
                        mfem::Coefficient& A_4, mfem::Coefficient& A_5, mfem::Coefficient& A_8, mfem::Coefficient& A_10,
                        mfem::Coefficient& A_11, mfem::Coefficient& A_13, mfem::Coefficient& A_14, mfem::Coefficient& A_15, 
                        mfem::GridFunction& S)
{// Check that K and S are defined on the same mesh.
    MFEM_VERIFY(K.FESpace()->GetNE() == S.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(K.FESpace()->GetMesh()->SpaceDimension() == S.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");
    
    int NE = S.FESpace()->GetNE(); 
    int dim = S.FESpace()->GetMesh()->SpaceDimension();
    mfem::Vector K_pip(dim), K_ppi(dim), K_ipp(dim);
    S = 0.;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = S.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = S.FESpace()->GetElementTransformation(el);

        K_pip = 0.;
        K_ppi = 0.;
        K_ipp = 0.;

        for(int i=0; i<dim; i++)
        {
            for(int p=0; p<dim; p++)
            {
                K_pip(i) += K[NE*(dim*dim*p+dim*i+p)+el];
                K_ppi(i) += K[NE*(dim*dim*p+dim*p+i)+el];
                K_ipp(i) += K[NE*(dim*dim*i+dim*p+p)+el];
            }
        }

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            double A_1_val = A_1.Eval(*Tr, int_point) * int_point.weight;
            double A_2_val = A_2.Eval(*Tr, int_point) * int_point.weight;
            double A_3_val = A_3.Eval(*Tr, int_point) * int_point.weight;
            double A_4_val = A_4.Eval(*Tr, int_point) * int_point.weight;
            double A_5_val = A_5.Eval(*Tr, int_point) * int_point.weight;
            double A_8_val = A_8.Eval(*Tr, int_point) * int_point.weight;
            double A_10_val = A_10.Eval(*Tr, int_point) * int_point.weight;
            double A_11_val = A_11.Eval(*Tr, int_point) * int_point.weight;
            double A_13_val = A_13.Eval(*Tr, int_point) * int_point.weight;
            double A_14_val = A_14.Eval(*Tr, int_point) * int_point.weight;
            double A_15_val = A_15.Eval(*Tr, int_point) * int_point.weight;

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int k=0; k<dim; k++)
                    {
                        int idx_ijk = NE*(dim*dim*i+dim*j+k)+el;
                    
                        S[idx_ijk] += A_10_val * K[idx_ijk];
                        S[idx_ijk] += A_11_val * K[NE*(dim*dim*j+dim*k+i)+el];
                        S[idx_ijk] += A_11_val * K[NE*(dim*dim*k+dim*i+j)+el];
                        S[idx_ijk] += A_13_val * K[NE*(dim*dim*i+dim*k+j)+el];
                        S[idx_ijk] += A_14_val * K[NE*(dim*dim*j+dim*i+k)+el];
                        S[idx_ijk] += A_15_val * K[NE*(dim*dim*k+dim*j+i)+el];

                        if(i == j)
                        {
                            S[idx_ijk] += K_ipp(k) * A_1_val; 
                            S[idx_ijk] += K_pip(k) * A_2_val; 
                            S[idx_ijk] += K_ppi(k) * A_3_val;
                        }
                        if(j == k)
                        {
                            S[idx_ijk] += K_ppi(i) * A_1_val;
                            S[idx_ijk] += K_ipp(i) * A_4_val;
                            S[idx_ijk] += K_pip(i) * A_5_val;
                        }
                        if(i == k)
                        {
                            S[idx_ijk] += K_ppi(j) * A_2_val;
                            S[idx_ijk] += K_ipp(j) * A_5_val;
                            S[idx_ijk] += K_pip(j) * A_8_val;
                        }
                    }
                }
            }
        }
    }
}

void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VonMisesStress)
{// Check that sigma and VonMisesStress are defined on the same mesh.
    MFEM_VERIFY(sigma.FESpace()->GetNE() == VonMisesStress.FESpace()->GetNE(), 
                "GridFunctions must be defined on the same mesh.");
    MFEM_VERIFY(sigma.FESpace()->GetMesh()->SpaceDimension() == VonMisesStress.FESpace()->GetMesh()->SpaceDimension(), 
                "GridFunctions must be defined on the same mesh.");

    int NE = sigma.FESpace()->GetNE();
    int dim = sigma.FESpace()->GetMesh()->SpaceDimension();
    VonMisesStress = 0.;

    for (int el=0; el<NE; el++)
    {
        double InnerProduct = 0., AverageTrace = 0.;
        for (int kk=0; kk<dim; kk++)
        {
            AverageTrace += sigma[NE*(dim*kk+kk)+el]/dim;
        }
        for (int kk=0; kk<dim; kk++)
        {
            sigma[NE*(dim*kk+kk)+el] -= AverageTrace;
        }
        for (int ii=0; ii<dim; ii++)
        {
            for (int jj=0; jj<dim; jj++)
            {
                InnerProduct += std::pow(sigma[NE*(dim*ii+jj)+el], 2);
            }
        }
        VonMisesStress[el] = std::sqrt(3./2.*InnerProduct);
    }
}
