#include "MicromorphicStressStrain.hpp"

void CalcDispGrad(const mfem::GridFunction& u, mfem::GridFunction& disp_grad)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u and disp_grad are defined on the same mesh.
    MFEM_VERIFY(NE == disp_grad.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == disp_grad.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx;
    mfem::Array<int> vdofs;
    
    disp_grad = 0.;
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
                        disp_grad[el+(dim*i+j)*NE] += int_point.weight * dNdx(k,j) * u[vdofs[k+i*dof]];
                    }
                }
            }
        }
    }
}

void CalcStrain(const mfem::GridFunction& u, mfem::GridFunction& eps)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u and eps are defined on the same mesh.
    MFEM_VERIFY(NE == eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Array<int> vdofs;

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
            
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int A=0; A<dof; A++)
                    {
                        eps[el+(dim*i+j)*NE] += int_point.weight * dNdx(A,j) * u[vdofs[A+i*dof]] / 2.;
                        eps[el+(dim*i+j)*NE] += int_point.weight * dNdx(A,i) * u[vdofs[A+j*dof]] / 2.;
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

    // Check that u and E are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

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
                    if (i==j) {E_(i,j) -= 1.;}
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

void CalcCauchyStress(const mfem::GridFunction& eps, mfem::Coefficient& mu, mfem::Coefficient& lambda, 
                       mfem::GridFunction& sigma)
{
    int NE = eps.FESpace()->GetNE();
    int dim = eps.FESpace()->GetMesh()->SpaceDimension();

    // Check that eps and sigma are defined on the same mesh.
    MFEM_VERIFY(NE == sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    int idx_ij, idx_kk;
    double mu_ip, lambda_ip;

    sigma = 0.;
    for (int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = eps.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = eps.FESpace()->GetElementTransformation(el);

        // Sum over the integration points (allows material properties to vary)
        for (int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            mu_ip = mu.Eval(*Tr, int_point);
            lambda_ip = lambda.Eval(*Tr, int_point);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    sigma[idx_ij] += 2. * mu_ip * eps[idx_ij] * int_point.weight;
                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            idx_kk = NE*(dim*k+k) + el;
                            sigma[idx_ij] += lambda_ip * eps[idx_kk] * int_point.weight;
                        }
                    }
                }
            }
        }
    }
}

void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress)
{       
    int NE = sigma.FESpace()->GetNE();
    int dim = sigma.FESpace()->GetMesh()->SpaceDimension();

    // Check that sigma and VonMisesStress are defined on the same mesh.
    MFEM_VERIFY(NE == VMStress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == VMStress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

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

void CalcMindlinRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, mfem::GridFunction& e)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u, phi, and e are defined on the same mesh.
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == e.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == e.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Vector N;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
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
        phi_vdofs.SetSize(dim*dim*dof_phi);
        
        u.FESpace()->GetElementVDofs(el,u_vdofs);
        phi.FESpace()->GetElementVDofs(el,phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);
            FE_phi->CalcShape(int_point, N);
            
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int A=0; A<dof_u; A++)
                    {
                        e[el+(dim*i+j)*NE] += int_point.weight * dNdx(A,j) * u[u_vdofs[A+i*dof_u]];
                    }
                    for(int A=0; A<dof_phi; A++)
                    {
                        e[el+(dim*i+j)*NE] -= int_point.weight * N(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                    }
                }
            }
        }
    }
}

void CalcMindlinDoubleStrain(const mfem::GridFunction& phi, mfem::GridFunction& K)
{
    int NE = phi.FESpace()->GetNE();
    int dim = phi.FESpace()->GetMesh()->SpaceDimension();

    // Check that phi and K are defined on the same mesh.
    MFEM_VERIFY(NE == K.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == K.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Array<int> vdofs;
    int idx_K, idx_phi;
    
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
            
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_phi = dim*i+j;
                    for(int k=0; k<dim; k++)
                    {
                        idx_K = dim*dim*i+dim*j+k;
                        for(int A=0; A<dof; A++)
                        {
                            K[el+idx_K*NE] += int_point.weight * dNdx(A,k) * phi[vdofs[A+idx_phi*dof]];
                        }
                    }
                }
            }
        }
    }
}

void CalcMindlinCauchyStress(const mfem::GridFunction& eps, const mfem::GridFunction& e,
                                const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma)
{
    int NE = eps.FESpace()->GetNE();
    int dim = eps.FESpace()->GetMesh()->SpaceDimension();

    // Check that eps, e, and sigma are defined on the same mesh
    MFEM_VERIFY(NE == e.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == e.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    int idx_ij, idx_ji, idx_k;
    double eps_trace, e_trace;
    double lambda, mu, g1, g2;
    
    sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = sigma.FESpace()->GetFE(el);

        eps_trace = 0.;
        e_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            eps_trace += eps[idx_k];
            e_trace += e[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = sigma.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            g1 = MicroMat.GetMatProp("g1")->Eval(*Tr, int_point);
            g2 = MicroMat.GetMatProp("g2")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;
                    
                    sigma[idx_ij] += 2. * mu * eps[idx_ij] * int_point.weight;
                    sigma[idx_ij] += g2 * (e[idx_ij] + e[idx_ji]) * int_point.weight;
                    if(i == j)
                    {
                        sigma[idx_ij] += lambda * eps_trace * int_point.weight;
                        sigma[idx_ij] += g1 * e_trace * int_point.weight;
                    }
                }
            }
        }
    }
}

void CalcMindlinRelativeStress(const mfem::GridFunction& eps, const mfem::GridFunction& e,
                                const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& s)
{
    int NE = eps.FESpace()->GetNE();
    int dim = eps.FESpace()->GetMesh()->SpaceDimension();

    // Check that eps, e, and s are defined on the same mesh.
    MFEM_VERIFY(NE == e.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == e.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == s.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == s.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    int idx_ij, idx_ji, idx_k;
    double eps_trace, e_trace;
    double b1, b2, b3, g1, g2;
    
    s = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = s.FESpace()->GetFE(el);

        eps_trace = 0.;
        e_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            eps_trace += eps[idx_k];
            e_trace += e[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = s.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            b1 = MicroMat.GetMatProp("b1")->Eval(*Tr, int_point);
            b2 = MicroMat.GetMatProp("b2")->Eval(*Tr, int_point);
            b3 = MicroMat.GetMatProp("b3")->Eval(*Tr, int_point);
            g1 = MicroMat.GetMatProp("g1")->Eval(*Tr, int_point);
            g2 = MicroMat.GetMatProp("g2")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;
                    
                    s[idx_ij] += b2 * e[idx_ij] * int_point.weight; 
                    s[idx_ij] += b3 * e[idx_ji] * int_point.weight;
                    s[idx_ij] += 2. * g2 * eps[idx_ij] * int_point.weight;
    
                    if(i == j)
                    {
                        s[idx_ij] += b1 * e_trace * int_point.weight;
                        s[idx_ij] += g1 * eps_trace * int_point.weight;
                    }
                }
            }
        }
    }
}

void CalcMindlinDoubleStress(const mfem::GridFunction& K, const IsotropicMicromorphicMaterial& MicroMat, 
                            mfem::GridFunction& S)
{
    int NE = K.FESpace()->GetNE(); 
    int dim = K.FESpace()->GetMesh()->SpaceDimension();

    // Check that K and S are defined on the same mesh.
    MFEM_VERIFY(NE == S.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == S.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ijk;
    double A1, A2, A3, A4, A5, A8, A10, A11, A13, A14, A15;
    mfem::Vector K_pip(dim), K_ppi(dim), K_ipp(dim);
    
    S = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = S.FESpace()->GetFE(el);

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
        
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = S.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
            A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
            A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
            A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
            A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
            A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int k=0; k<dim; k++)
                    {
                        idx_ijk = NE*(dim*dim*i+dim*j+k)+el;
                    
                        S[idx_ijk] += A10 * K[idx_ijk] * int_point.weight;
                        S[idx_ijk] += A11 * K[NE*(dim*dim*j+dim*k+i)+el] * int_point.weight;
                        S[idx_ijk] += A11 * K[NE*(dim*dim*k+dim*i+j)+el] * int_point.weight;
                        S[idx_ijk] += A13 * K[NE*(dim*dim*i+dim*k+j)+el] * int_point.weight;
                        S[idx_ijk] += A14 * K[NE*(dim*dim*j+dim*i+k)+el] * int_point.weight;
                        S[idx_ijk] += A15 * K[NE*(dim*dim*k+dim*j+i)+el] * int_point.weight;

                        if(i == j)
                        {
                            S[idx_ijk] += K_ipp(k) * A1 * int_point.weight; 
                            S[idx_ijk] += K_pip(k) * A2 * int_point.weight; 
                            S[idx_ijk] += K_ppi(k) * A3 * int_point.weight;
                        }
                        if(j == k)
                        {
                            S[idx_ijk] += K_ppi(i) * A1 * int_point.weight;
                            S[idx_ijk] += K_ipp(i) * A4 * int_point.weight;
                            S[idx_ijk] += K_pip(i) * A5 * int_point.weight;
                        }
                        if(i == k)
                        {
                            S[idx_ijk] += K_ppi(j) * A2 * int_point.weight;
                            S[idx_ijk] += K_ipp(j) * A5 * int_point.weight;
                            S[idx_ijk] += K_pip(j) * A8 * int_point.weight;
                        }
                    }
                }
            }
        }
    }
}

void CalcEringenRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                mfem::GridFunction& eps)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u, phi, and eps are defined on the same mesh.
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Vector N;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    eps = 0.;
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
        phi_vdofs.SetSize(dim*dim*dof_phi);

        u.FESpace()->GetElementVDofs(el,u_vdofs);
        phi.FESpace()->GetElementVDofs(el,phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);
            FE_phi->CalcShape(int_point, N);
            
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int A=0; A<dof_u; A++)
                    {
                        eps[el+(dim*i+j)*NE] += int_point.weight * dNdx(A,i) * u[u_vdofs[A+j*dof_u]];
                    }
                    for(int A=0; A<dof_phi; A++)
                    {
                        eps[el+(dim*i+j)*NE] += int_point.weight * N(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                    }
                }
            }
        }
    }
}

void CalcEringenDoubleStrain(const mfem::GridFunction& phi, mfem::GridFunction& gamma)
{
    CalcMindlinDoubleStrain(phi, gamma);
}

void CalcEringenUnsymCauchyStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                    const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma)
{
    int NE = e.FESpace()->GetNE();
    int dim = e.FESpace()->GetMesh()->SpaceDimension();

    // Check that eps, e, and sigma are defined on the same mesh.
    MFEM_VERIFY(NE == eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double eps_trace, e_trace;
    double lambda, mu, eta, nu, kappa, tau, sigma_;
    
    sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = sigma.FESpace()->GetFE(el);

        eps_trace = 0.;
        e_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            e_trace += e[idx_k];
            eps_trace += eps[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = sigma.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;
                    
                    sigma[idx_ij] += 2. * (mu + sigma_) * e[idx_ij] * int_point.weight;
                    sigma[idx_ij] += kappa * eps[idx_ij] * int_point.weight;
                    sigma[idx_ij] += nu * eps[idx_ji] * int_point.weight;

                    if(i == j)
                    {
                        sigma[idx_ij] += (lambda + tau) * e_trace * int_point.weight;
                        sigma[idx_ij] += eta * eps_trace * int_point.weight;
                    }
                }
            }
        }
    }
}

void CalcEringenSymCauchyStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& s)
{
    int NE = e.FESpace()->GetNE();
    int dim = e.FESpace()->GetMesh()->SpaceDimension();

    // Check that eps, e, and s are defined on the same mesh.
    MFEM_VERIFY(NE == eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == s.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == s.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double eps_trace, e_trace;
    double lambda, mu, eta, nu, kappa, tau, sigma;
    
    s = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = s.FESpace()->GetFE(el);

        eps_trace = 0.;
        e_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            e_trace += e[idx_k];
            eps_trace += eps[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = s.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;
                    
                    s[idx_ij] += 2. * (mu + 2.*sigma) * e[idx_ij] * int_point.weight; 
                    s[idx_ij] += (kappa + nu - sigma) * eps[idx_ij] * int_point.weight;
                    s[idx_ij] += (kappa + nu - sigma) * eps[idx_ji] * int_point.weight;

                    if(i == j)
                    {
                        s[idx_ij] += (lambda + 2.*tau) * e_trace * int_point.weight;
                        s[idx_ij] += (2.*eta - tau) * eps_trace * int_point.weight;
                    }
                }
            }
        }
    }
}

void CalcEringenDoubleStress(const mfem::GridFunction& gamma, const IsotropicMicromorphicMaterial& MicroMat, 
                                mfem::GridFunction& m)
{
    int NE = gamma.FESpace()->GetNE(); 
    int dim = gamma.FESpace()->GetMesh()->SpaceDimension();

    // Check that gamma and m are defined on the same mesh.
    MFEM_VERIFY(NE == m.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == m.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_kij;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    mfem::Vector gamma_pip(dim), gamma_ppi(dim), gamma_ipp(dim);
    
    m = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = m.FESpace()->GetFE(el);

        gamma_pip = 0.;
        gamma_ppi = 0.;
        gamma_ipp = 0.;
        for(int i=0; i<dim; i++)
        {
            for(int p=0; p<dim; p++)
            {
                gamma_pip(i) += gamma[NE*(dim*dim*p+dim*i+p)+el];
                gamma_ppi(i) += gamma[NE*(dim*dim*p+dim*p+i)+el];
                gamma_ipp(i) += gamma[NE*(dim*dim*i+dim*p+p)+el];
            }
        }
        
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = m.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            tau1 = MicroMat.GetMatProp("tau1")->Eval(*Tr, int_point);
            tau2 = MicroMat.GetMatProp("tau2")->Eval(*Tr, int_point);
            tau3 = MicroMat.GetMatProp("tau3")->Eval(*Tr, int_point);
            tau4 = MicroMat.GetMatProp("tau4")->Eval(*Tr, int_point);
            tau5 = MicroMat.GetMatProp("tau5")->Eval(*Tr, int_point);
            tau6 = MicroMat.GetMatProp("tau6")->Eval(*Tr, int_point);
            tau7 = MicroMat.GetMatProp("tau7")->Eval(*Tr, int_point);
            tau8 = MicroMat.GetMatProp("tau8")->Eval(*Tr, int_point);
            tau9 = MicroMat.GetMatProp("tau9")->Eval(*Tr, int_point);
            tau10 = MicroMat.GetMatProp("tau10")->Eval(*Tr, int_point);
            tau11 = MicroMat.GetMatProp("tau11")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int k=0; k<dim; k++)
                    {
                        idx_kij = NE*(dim*dim*k+dim*i+j)+el;
                    
                        m[idx_kij] += tau7 * gamma[NE*(dim*dim*i+dim*j+k)+el] * int_point.weight;
                        m[idx_kij] += tau8 * gamma[NE*(dim*dim*j+dim*k+i)+el] * int_point.weight;
                        m[idx_kij] += tau8 * gamma[idx_kij] * int_point.weight;
                        m[idx_kij] += tau9 * gamma[NE*(dim*dim*i+dim*k+j)+el] * int_point.weight;
                        m[idx_kij] += tau10 * gamma[NE*(dim*dim*j+dim*i+k)+el] * int_point.weight;
                        m[idx_kij] += tau11 * gamma[NE*(dim*dim*k+dim*j+i)+el] * int_point.weight;

                        if(i == j)
                        {
                            m[idx_kij] += gamma_ipp(k) * tau1 * int_point.weight;
                            m[idx_kij] += gamma_pip(k) * tau2 * int_point.weight;
                            m[idx_kij] += gamma_ppi(k) * tau3 * int_point.weight;
                        }
                        if(j == k)
                        {
                            m[idx_kij] += gamma_ppi(i) * tau1 * int_point.weight;
                            m[idx_kij] += gamma_ipp(i) * tau4 * int_point.weight;
                            m[idx_kij] += gamma_pip(i) * tau5 * int_point.weight;
                        }
                        if(i == k)
                        {
                            m[idx_kij] += gamma_ppi(j) * tau2 * int_point.weight;
                            m[idx_kij] += gamma_ipp(j) * tau5 * int_point.weight;
                            m[idx_kij] += gamma_pip(j) * tau6 * int_point.weight;
                        }
                    }
                }
            }
        }
    }
}

void CalcEringenFDRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    mfem::GridFunction& Eps)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    mfem::DenseMatrix F(dim), chi(dim), Eps_(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    Eps = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, chi, Eps_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) {Eps_(i,j) -= 1.;}
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Eps[el+(dim*i+j)*NE] += Eps_(i,j) * int_point.weight;
                }
            }
        }
    }
}

void CalcEringenFDDoubleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, mfem::GridFunction& Gamma)
{
    int NE = u.FESpace()->GetNE(); 
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Gamma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Gamma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    mfem::DenseMatrix F(dim), dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseTensor Gamma_(dim, dim, dim), Grad_phi(dim, dim, dim);
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    Gamma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int dof_u = FE_u->GetDof();

        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);
        u_vdofs.SetSize(dim*dof_u);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int dof_phi = FE_phi->GetDof();

        dNdeta_phi.SetSize(dof_phi, dim);
        dNdx_phi.SetSize(dof_phi, dim);
        phi_vdofs.SetSize(dim*dim*dof_phi);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            
            FE_phi->CalcDShape(int_point, dNdeta_phi);
            mfem::Mult(dNdeta_phi, Tr->InverseJacobian(), dNdx_phi);

            F = 0.; Grad_phi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }

                    for (int A=0; A<dof_phi; A++)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        }
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }
                }
            }

            Gamma_ = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            Gamma_(i,j,k) += F(p,i) * Grad_phi(p,j,k);
                        }
                    }
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        Gamma[el+(dim*dim*i+dim*j+k)*NE] += Gamma_(i,j,k) * int_point.weight;
                    }
                }
            }
        }
    }
}

void CalcEringenFDUnsymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                    const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& S)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == S.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == S.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix F(dim), chi(dim), S_(dim), E(dim), Eps(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    S = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            S_ = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S_(i,j) += 2. * (mu + sigma) * E(i,j); 
                    S_(i,j) += kappa * Eps(i,j);
                    S_(i,j) += nu * Eps(j,i);

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S_(i,j) += (lambda + tau) * E(k,k);
                            S_(i,j) += eta * Eps(k,k);
                        }
                    }
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S[NE*(dim*i+j) + el] += S_(i,j)*int_point.weight;
                }
            }
        }
    }
}

void CalcEringenFDSymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& Sigma)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == Sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma_;
    mfem::DenseMatrix F(dim), chi(dim), Sigma_(dim), E(dim), Eps(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    Sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);
        
            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            Sigma_ = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma_(i,j) += 2. * (mu + 2.*sigma_) * E(i,j); 
                    Sigma_(i,j) += (kappa + nu - sigma_) * (Eps(i,j) + Eps(j,i));

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            Sigma_(i,j) += (lambda + 2.*tau) * E(k,k);
                            Sigma_(i,j) += (2.*eta - tau) * Eps(k,k);
                        }
                    }
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma[NE*(dim*i+j) + el] += Sigma_(i,j)*int_point.weight;
                }
            }
        }
    }
}

void CalcEringenFDUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                    const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& P)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == P.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == P.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix F(dim), chi(dim), S(dim), E(dim), Eps(dim), P_(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    P = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.; chi = 0.; 
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            S = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) += 2. * (mu + sigma) * E(i,j); 
                    S(i,j) += kappa * Eps(i,j);
                    S(i,j) += nu * Eps(j,i);

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S(i,j) += (lambda + tau) * E(k,k);
                            S(i,j) += eta * Eps(k,k);
                        }
                    }
                }
            }

            mfem::MultABt(S, F, P_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    P[NE*(dim*i+j) + el] += P_(i,j)*int_point.weight;
                }
            }
        }
    }
}

void CalcEringenFDSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& Pi)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == Pi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Pi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix F(dim), chi(dim), Sigma(dim), E(dim), Eps(dim), Pi_(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    Pi = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            Sigma = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma(i,j) += 2. * (mu + 2.*sigma) * E(i,j); 
                    Sigma(i,j) += (kappa + nu - sigma) * (Eps(i,j) + Eps(j,i));

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            Sigma(i,j) += (lambda + 2.*tau) * E(k,k);
                            Sigma(i,j) += (2.*eta - tau) * Eps(k,k);
                        }
                    }
                }
            }

            mfem::MultABt(Sigma, F, Pi_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Pi[NE*(dim*i+j) + el] += Pi_(i,j)*int_point.weight;
                }
            }
        }
    }
}

void CalcEringenFDUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                    const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma_mp, J;
    mfem::DenseMatrix F(dim), chi(dim), S(dim), E(dim), Eps(dim), P_(dim), sigma_(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_mp = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            S = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) += 2. * (mu + sigma_mp) * E(i,j); 
                    S(i,j) += kappa * Eps(i,j);
                    S(i,j) += nu * Eps(j,i);

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S(i,j) += (lambda + tau) * E(k,k);
                            S(i,j) += eta * Eps(k,k);
                        }
                    }
                }
            }

            J = F.Det();
            mfem::MultABt(S, F, P_);
            mfem::Mult(F, P_, sigma_);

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

void CalcEringenFDSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                    const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& s)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == s.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == s.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma, J;
    mfem::DenseMatrix F(dim), chi(dim), Sigma(dim), E(dim), Eps(dim), Pi(dim), s_(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    s = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);


        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            Sigma = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma(i,j) += 2. * (mu + 2.*sigma) * E(i,j); 
                    Sigma(i,j) += (kappa + nu - sigma) * (Eps(i,j) + Eps(j,i));

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            Sigma(i,j) += (lambda + 2.*tau) * E(k,k);
                            Sigma(i,j) += (2.*eta - tau) * Eps(k,k);
                        }
                    }
                }
            }

            J = F.Det();
            mfem::MultABt(Sigma, F, Pi);
            mfem::Mult(F, Pi, s_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    s[NE*(dim*i+j) + el] += s_(i,j) * int_point.weight / J;
                }
            }
        }
    }
}

void CalcEringenFDDoubleStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                const IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& m)
{
    int NE = u.FESpace()->GetNE(); 
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == m.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == m.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11, J;
    mfem::Vector N_phi;
    mfem::DenseMatrix F(dim), chi(dim), dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseTensor Gamma(dim, dim, dim), Grad_phi(dim, dim, dim), M(dim, dim, dim);
    mfem::DenseTensor tmp1(dim, dim, dim), tmp2(dim, dim, dim);
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    m = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int dof_u = FE_u->GetDof();

        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);
        u_vdofs.SetSize(dim*dof_u);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int dof_phi = FE_phi->GetDof();

        dNdeta_phi.SetSize(dof_phi, dim);
        dNdx_phi.SetSize(dof_phi, dim);
        N_phi.SetSize(dof_phi);
        phi_vdofs.SetSize(dim*dim*dof_phi);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            
            FE_phi->CalcShape(int_point, N_phi);
            FE_phi->CalcDShape(int_point, dNdeta_phi);
            mfem::Mult(dNdeta_phi, Tr->InverseJacobian(), dNdx_phi);

            tau1 = MicroMat.GetMatProp("tau1")->Eval(*Tr, int_point);
            tau2 = MicroMat.GetMatProp("tau2")->Eval(*Tr, int_point);
            tau3 = MicroMat.GetMatProp("tau3")->Eval(*Tr, int_point);
            tau4 = MicroMat.GetMatProp("tau4")->Eval(*Tr, int_point);
            tau5 = MicroMat.GetMatProp("tau5")->Eval(*Tr, int_point);
            tau6 = MicroMat.GetMatProp("tau6")->Eval(*Tr, int_point);
            tau7 = MicroMat.GetMatProp("tau7")->Eval(*Tr, int_point);
            tau8 = MicroMat.GetMatProp("tau8")->Eval(*Tr, int_point);
            tau9 = MicroMat.GetMatProp("tau9")->Eval(*Tr, int_point);
            tau10 = MicroMat.GetMatProp("tau10")->Eval(*Tr, int_point);
            tau11 = MicroMat.GetMatProp("tau11")->Eval(*Tr, int_point);

            F = 0.; chi = 0.; Grad_phi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }

                    for (int A=0; A<dof_phi; A++)
                    {
                        chi(i,j) += N_phi(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        for (int k=0; k<dim; k++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        }
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                        chi(i,j) += 1.;
                    }
                }
            }

            Gamma = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            Gamma(i,j,k) += F(p,i) * Grad_phi(p,j,k);
                        }
                    }
                }
            }

            M = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                            M(k,i,j) += tau7 * Gamma(i,j,k);
                            M(k,i,j) += tau8 * Gamma(j,k,i);
                            M(k,i,j) += tau8 * Gamma(k,i,j);
                            M(k,i,j) += tau9 * Gamma(i,k,j);
                            M(k,i,j) += tau10 * Gamma(j,i,k);
                            M(k,i,j) += tau11 * Gamma(k,j,i);

                        for (int p=0; p<dim; p++)
                        {
                            if(i == j)
                            {
                                M(k,i,j) += tau1 * Gamma(k,p,p);
                                M(k,i,j) += tau2 * Gamma(p,k,p);
                                M(k,i,j) += tau3 * Gamma(p,p,k);
                            }
                            
                            if(j == k)
                            {
                                M(k,i,j) += tau1 * Gamma(p,p,i);
                                M(k,i,j) += tau4 * Gamma(i,p,p);
                                M(k,i,j) += tau5 * Gamma(p,i,p);
                            }
                            
                            if(i == k)
                            {
                                M(k,i,j) += tau2 * Gamma(p,p,j);
                                M(k,i,j) += tau5 * Gamma(j,p,p);
                                M(k,i,j) += tau6 * Gamma(p,j,p);
                            }
                        }
                    }
                }
            }

            tmp1 = 0.;
            for (int k=0; k<dim; k++)
            {
                for (int n=0; n<dim; n++)
                {
                    for (int p=0; p<dim; p++)
                    {
                        for (int q=0; q<dim; q++)
                        {
                            tmp1(k,n,p) += F(k,q) * M(q,n,p);
                        }
                    }
                }
            }

            tmp2 = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int k=0; k<dim; k++)
                {
                    for (int p=0; p<dim; p++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            tmp2(k,i,p) += F(i,n) * tmp1(k,n,p);
                        }
                    }
                }
            }

            tmp1 = 0.;
            for (int j=0; j<dim; j++)
            {
                for (int k=0; k<dim; k++)
                {
                    for (int i=0; i<dim; i++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            tmp1(k,i,j) += tmp2(k,i,p) * chi(j,p);
                        }
                    }
                }
            }

            J = F.Det();
            for (int k=0; k<dim; k++)
            {
                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        m[NE*(dim*dim*k+dim*i+j) + el] += tmp1(k,i,j) * int_point.weight / J;
                    }
                }
            }
        }
    }
}

double GetFDIsotropicMicromorphicHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const IsotropicMicromorphicMaterial &MicroMat)
{
    int NE = u.FESpace()->GetNE(); 
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    double ip_free_energy, total_free_energy = 0.;
    mfem::Vector N_phi;
    mfem::DenseMatrix F(dim), chi(dim), E(dim), Eps(dim);
    mfem::DenseMatrix dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseTensor Gamma(dim, dim, dim), Grad_phi(dim, dim, dim);
    mfem::Array<int> u_vdofs, phi_vdofs;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int dof_u = FE_u->GetDof();

        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);
        u_vdofs.SetSize(dim*dof_u);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int dof_phi = FE_phi->GetDof();

        dNdeta_phi.SetSize(dof_phi, dim);
        dNdx_phi.SetSize(dof_phi, dim);
        N_phi.SetSize(dof_phi);
        phi_vdofs.SetSize(dim*dim*dof_phi);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            
            FE_phi->CalcShape(int_point, N_phi);
            FE_phi->CalcDShape(int_point, dNdeta_phi);
            mfem::Mult(dNdeta_phi, Tr->InverseJacobian(), dNdx_phi);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);
            tau1 = MicroMat.GetMatProp("tau1")->Eval(*Tr, int_point);
            tau2 = MicroMat.GetMatProp("tau2")->Eval(*Tr, int_point);
            tau3 = MicroMat.GetMatProp("tau3")->Eval(*Tr, int_point);
            tau4 = MicroMat.GetMatProp("tau4")->Eval(*Tr, int_point);
            tau5 = MicroMat.GetMatProp("tau5")->Eval(*Tr, int_point);
            tau6 = MicroMat.GetMatProp("tau6")->Eval(*Tr, int_point);
            tau7 = MicroMat.GetMatProp("tau7")->Eval(*Tr, int_point);
            tau8 = MicroMat.GetMatProp("tau8")->Eval(*Tr, int_point);
            tau9 = MicroMat.GetMatProp("tau9")->Eval(*Tr, int_point);
            tau10 = MicroMat.GetMatProp("tau10")->Eval(*Tr, int_point);
            tau11 = MicroMat.GetMatProp("tau11")->Eval(*Tr, int_point);

            F = 0.; chi = 0.; Grad_phi = 0.;
            
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }

                    for (int A=0; A<dof_phi; A++)
                    {
                        chi(i,j) += N_phi(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        for (int k=0; k<dim; k++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        }
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                        chi(i,j) += 1.;
                    }
                }
            }

            mfem::MultAtB(F, F, E);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E(i,j) /= 2.;
                }
            }

            Gamma = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            Gamma(i,j,k) += F(p,i) * Grad_phi(p,j,k);
                        }
                    }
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

                            ip_free_energy += Eps(k,l) * (eta-tau)*(k==l)*(m==n) * Eps(m,n) / 2.;
                            ip_free_energy += Eps(k,l) * (kappa-sigma)*(k==m)*(l==n) * Eps(m,n) / 2.;
                            ip_free_energy += Eps(k,l) * (nu-sigma)*(k==n)*(l==m) * Eps(m,n) / 2.;

                            for (int p=0; p<dim; p++)
                            {
                                for (int q=0; q<dim; q++)
                                {
                                    ip_free_energy += Gamma(k,l,m) * tau1*(k==l)*(m==n)*(p==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau1*(k==q)*(l==m)*(n==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau2*(k==l)*(m==p)*(n==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau2*(k==m)*(l==q)*(n==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau3*(k==l)*(m==q)*(n==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau4*(k==n)*(l==m)*(p==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau5*(k==m)*(l==n)*(p==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau5*(k==p)*(l==m)*(n==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau6*(k==m)*(l==p)*(n==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau7*(k==n)*(l==p)*(m==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau8*(k==p)*(l==q)*(m==n) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau8*(k==q)*(l==n)*(m==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau9*(k==n)*(l==q)*(m==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau10*(k==p)*(l==n)*(m==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau11*(k==q)*(l==p)*(m==n) * Gamma(n,p,q) / 2.;
                                }
                            }

                            ip_free_energy += E(k,l) * tau*(k==l)*(m==n) * Eps(m,n);
                            ip_free_energy += E(k,l) * sigma*((k==m)*(l==n) + (k==n)*(l==m)) * Eps(m,n);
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
void CalcFungEringenFDUnsymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& S)
{
    int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == S.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == S.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), E_(dim), S_(dim), dNdeta_u, dNdx_u, Eps(dim);
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;

    S = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            a = MicroMat.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = MicroMat.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = MicroMat.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = MicroMat.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = MicroMat.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = MicroMat.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = MicroMat.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = MicroMat.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = MicroMat.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = MicroMat.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = MicroMat.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E_);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E_(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E_(i,j) /= 2.;
                }
            }

            S_ = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S_(i,j) += 2. * sigma_ * E_(i,j); 
                    S_(i,j) += kappa * Eps(i,j);
                    S_(i,j) += nu * Eps(j,i);

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S_(i,j) += tau * E_(k,k);
                            S_(i,j) += eta * Eps(k,k);
                        }
                    }
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);

                S_(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1))*std::exp(Lambda);
                S_(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                S_(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                S_(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
                Lambda += 2.*A7*E_(0,1)*E_(2,2);
                Lambda += 2.*A8*E_(0,1)*E_(1,2);
                Lambda += 2.*A9*E_(0,1)*E_(0,2);
                Lambda += A10*std::pow(E_(2,2), 2);
                Lambda += 2.*A11*E_(0,0)*E_(2,2);
                Lambda += 2.*A12*E_(1,1)*E_(2,2);
                Lambda += A13*std::pow(E_(0,2), 2);
                Lambda += 2.*A14*E_(0,2)*E_(0,0);
                Lambda += 2.*A15*E_(0,2)*E_(1,1);
                Lambda += 2.*A16*E_(0,2)*E_(2,2);
                Lambda += 2.*A17*E_(0,2)*E_(1,2);
                Lambda += A18*std::pow(E_(1,2), 2);
                Lambda += 2.*A19*E_(1,2)*E_(0,0);
                Lambda += 2.*A20*E_(1,2)*E_(1,1);
                Lambda += 2.*A21*E_(1,2)*E_(2,2);

                S_(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1) + A11*E_(2,2) + A14*E_(0,2) + A19*E_(1,2))*std::exp(Lambda);
                S_(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                S_(0,2) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                S_(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                S_(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1) + A12*E_(2,2) + A15*E_(0,2) + A20*E_(1,2))*std::exp(Lambda);
                S_(1,2) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                S_(2,0) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                S_(2,1) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                S_(2,2) += a*(A7*E_(0,1) + A10*E_(2,2) + A11*E_(0,0) + A12*E_(1,1) + A16*E_(0,2) + A12*E_(2,3))*std::exp(Lambda);                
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

// Explicit instantiations for 2-D
template void CalcFungEringenFDUnsymPK2Stress<2>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& S);

// Explicit instantiation for 3-D
template void CalcFungEringenFDUnsymPK2Stress<3>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& S);

template<int dim>
void CalcFungEringenFDSymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& Sigma)
{
    int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), E_(dim), Sigma_(dim), Eps(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    Sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            a = MicroMat.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = MicroMat.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = MicroMat.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = MicroMat.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = MicroMat.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = MicroMat.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = MicroMat.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = MicroMat.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = MicroMat.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = MicroMat.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = MicroMat.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E_);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E_(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E_(i,j) /= 2.;
                }
            }

            Sigma_ = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma_(i,j) += 4. * sigma_ * E_(i,j); 
                    Sigma_(i,j) += (kappa + nu - sigma_) * (Eps(i,j) + Eps(j,i));

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            Sigma_(i,j) += 2. * tau * E_(k,k);
                            Sigma_(i,j) += (2.*eta - tau) * Eps(k,k);
                        }
                    }
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);

                Sigma_(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1))*std::exp(Lambda);
                Sigma_(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                Sigma_(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                Sigma_(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
                Lambda += 2.*A7*E_(0,1)*E_(2,2);
                Lambda += 2.*A8*E_(0,1)*E_(1,2);
                Lambda += 2.*A9*E_(0,1)*E_(0,2);
                Lambda += A10*std::pow(E_(2,2), 2);
                Lambda += 2.*A11*E_(0,0)*E_(2,2);
                Lambda += 2.*A12*E_(1,1)*E_(2,2);
                Lambda += A13*std::pow(E_(0,2), 2);
                Lambda += 2.*A14*E_(0,2)*E_(0,0);
                Lambda += 2.*A15*E_(0,2)*E_(1,1);
                Lambda += 2.*A16*E_(0,2)*E_(2,2);
                Lambda += 2.*A17*E_(0,2)*E_(1,2);
                Lambda += A18*std::pow(E_(1,2), 2);
                Lambda += 2.*A19*E_(1,2)*E_(0,0);
                Lambda += 2.*A20*E_(1,2)*E_(1,1);
                Lambda += 2.*A21*E_(1,2)*E_(2,2);

                Sigma_(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1) + A11*E_(2,2) + A14*E_(0,2) + A19*E_(1,2))*std::exp(Lambda);
                Sigma_(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                Sigma_(0,2) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                Sigma_(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                Sigma_(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1) + A12*E_(2,2) + A15*E_(0,2) + A20*E_(1,2))*std::exp(Lambda);
                Sigma_(1,2) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                Sigma_(2,0) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                Sigma_(2,1) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                Sigma_(2,2) += a*(A7*E_(0,1) + A10*E_(2,2) + A11*E_(0,0) + A12*E_(1,1) + A16*E_(0,2) + A12*E_(2,3))*std::exp(Lambda);                
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma[NE*(dim*i+j) + el] += Sigma_(i,j) * int_point.weight;
                }
            }
        }
    }
}

// Explicit instantiation for 2-D
template void CalcFungEringenFDSymPK2Stress<2>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& Sigma);

// Explicit instantiation for 3-D
template void CalcFungEringenFDSymPK2Stress<3>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& Sigma);

template<int dim>
void CalcFungEringenFDUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& P)
{
    int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == P.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == P.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), E_(dim), S(dim), dNdeta_u, dNdx_u, Eps(dim), P_(dim);
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;

    P = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            a = MicroMat.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = MicroMat.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = MicroMat.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = MicroMat.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = MicroMat.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = MicroMat.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = MicroMat.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = MicroMat.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = MicroMat.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = MicroMat.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = MicroMat.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E_);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E_(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E_(i,j) /= 2.;
                }
            }

            S = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) += 2. * sigma_ * E_(i,j); 
                    S(i,j) += kappa * Eps(i,j);
                    S(i,j) += nu * Eps(j,i);

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S(i,j) += tau * E_(k,k);
                            S(i,j) += eta * Eps(k,k);
                        }
                    }
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);

                S(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1))*std::exp(Lambda);
                S(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                S(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                S(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
                Lambda += 2.*A7*E_(0,1)*E_(2,2);
                Lambda += 2.*A8*E_(0,1)*E_(1,2);
                Lambda += 2.*A9*E_(0,1)*E_(0,2);
                Lambda += A10*std::pow(E_(2,2), 2);
                Lambda += 2.*A11*E_(0,0)*E_(2,2);
                Lambda += 2.*A12*E_(1,1)*E_(2,2);
                Lambda += A13*std::pow(E_(0,2), 2);
                Lambda += 2.*A14*E_(0,2)*E_(0,0);
                Lambda += 2.*A15*E_(0,2)*E_(1,1);
                Lambda += 2.*A16*E_(0,2)*E_(2,2);
                Lambda += 2.*A17*E_(0,2)*E_(1,2);
                Lambda += A18*std::pow(E_(1,2), 2);
                Lambda += 2.*A19*E_(1,2)*E_(0,0);
                Lambda += 2.*A20*E_(1,2)*E_(1,1);
                Lambda += 2.*A21*E_(1,2)*E_(2,2);

                S(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1) + A11*E_(2,2) + A14*E_(0,2) + A19*E_(1,2))*std::exp(Lambda);
                S(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                S(0,2) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                S(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                S(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1) + A12*E_(2,2) + A15*E_(0,2) + A20*E_(1,2))*std::exp(Lambda);
                S(1,2) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                S(2,0) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                S(2,1) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                S(2,2) += a*(A7*E_(0,1) + A10*E_(2,2) + A11*E_(0,0) + A12*E_(1,1) + A16*E_(0,2) + A12*E_(2,3))*std::exp(Lambda);                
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

// Explicit instantiations for 2-D
template void CalcFungEringenFDUnsymPK1Stress<2>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& P);

// Explicit instantiation for 3-D
template void CalcFungEringenFDUnsymPK1Stress<3>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& P);

template<int dim>
void CalcFungEringenFDSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& Pi)
{
    int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Pi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Pi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), E_(dim), Sigma(dim), Eps(dim), dNdeta_u, dNdx_u, Pi_(dim);
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    Pi = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            a = MicroMat.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = MicroMat.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = MicroMat.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = MicroMat.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = MicroMat.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = MicroMat.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = MicroMat.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = MicroMat.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = MicroMat.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = MicroMat.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = MicroMat.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; chi = 0.; 
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E_);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E_(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E_(i,j) /= 2.;
                }
            }

            Sigma = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma(i,j) += 4. * sigma_ * E_(i,j); 
                    Sigma(i,j) += (kappa + nu - sigma_) * (Eps(i,j) + Eps(j,i));

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            Sigma(i,j) += 2. * tau * E_(k,k);
                            Sigma(i,j) += (2.*eta - tau) * Eps(k,k);
                        }
                    }
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);

                Sigma(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1))*std::exp(Lambda);
                Sigma(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                Sigma(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                Sigma(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
                Lambda += 2.*A7*E_(0,1)*E_(2,2);
                Lambda += 2.*A8*E_(0,1)*E_(1,2);
                Lambda += 2.*A9*E_(0,1)*E_(0,2);
                Lambda += A10*std::pow(E_(2,2), 2);
                Lambda += 2.*A11*E_(0,0)*E_(2,2);
                Lambda += 2.*A12*E_(1,1)*E_(2,2);
                Lambda += A13*std::pow(E_(0,2), 2);
                Lambda += 2.*A14*E_(0,2)*E_(0,0);
                Lambda += 2.*A15*E_(0,2)*E_(1,1);
                Lambda += 2.*A16*E_(0,2)*E_(2,2);
                Lambda += 2.*A17*E_(0,2)*E_(1,2);
                Lambda += A18*std::pow(E_(1,2), 2);
                Lambda += 2.*A19*E_(1,2)*E_(0,0);
                Lambda += 2.*A20*E_(1,2)*E_(1,1);
                Lambda += 2.*A21*E_(1,2)*E_(2,2);

                Sigma(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1) + A11*E_(2,2) + A14*E_(0,2) + A19*E_(1,2))*std::exp(Lambda);
                Sigma(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                Sigma(0,2) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                Sigma(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                Sigma(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1) + A12*E_(2,2) + A15*E_(0,2) + A20*E_(1,2))*std::exp(Lambda);
                Sigma(1,2) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                Sigma(2,0) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                Sigma(2,1) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                Sigma(2,2) += a*(A7*E_(0,1) + A10*E_(2,2) + A11*E_(0,0) + A12*E_(1,1) + A16*E_(0,2) + A12*E_(2,3))*std::exp(Lambda);                
            }

            mfem::MultABt(Sigma, F, Pi_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Pi[NE*(dim*i+j) + el] += Pi_(i,j) * int_point.weight;
                }
            }
        }
    }
}

// Explicit instantiation for 2-D
template void CalcFungEringenFDSymPK1Stress<2>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& Pi);

// Explicit instantiation for 3-D
template void CalcFungEringenFDSymPK1Stress<3>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& Pi);

template<int dim>
void CalcFungEringenFDUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma)
{
    int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_mp, J;
    mfem::DenseMatrix F(dim), chi(dim), E_(dim), S(dim), dNdeta_u, dNdx_u, Eps(dim), P(dim), sigma_(dim);
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;

    sigma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            a = MicroMat.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = MicroMat.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_mp = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = MicroMat.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = MicroMat.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = MicroMat.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = MicroMat.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = MicroMat.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = MicroMat.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = MicroMat.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = MicroMat.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = MicroMat.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E_);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E_(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E_(i,j) /= 2.;
                }
            }

            S = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) += 2. * sigma_mp * E_(i,j); 
                    S(i,j) += kappa * Eps(i,j);
                    S(i,j) += nu * Eps(j,i);

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S(i,j) += tau * E_(k,k);
                            S(i,j) += eta * Eps(k,k);
                        }
                    }
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);

                S(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1))*std::exp(Lambda);
                S(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                S(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                S(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
                Lambda += 2.*A7*E_(0,1)*E_(2,2);
                Lambda += 2.*A8*E_(0,1)*E_(1,2);
                Lambda += 2.*A9*E_(0,1)*E_(0,2);
                Lambda += A10*std::pow(E_(2,2), 2);
                Lambda += 2.*A11*E_(0,0)*E_(2,2);
                Lambda += 2.*A12*E_(1,1)*E_(2,2);
                Lambda += A13*std::pow(E_(0,2), 2);
                Lambda += 2.*A14*E_(0,2)*E_(0,0);
                Lambda += 2.*A15*E_(0,2)*E_(1,1);
                Lambda += 2.*A16*E_(0,2)*E_(2,2);
                Lambda += 2.*A17*E_(0,2)*E_(1,2);
                Lambda += A18*std::pow(E_(1,2), 2);
                Lambda += 2.*A19*E_(1,2)*E_(0,0);
                Lambda += 2.*A20*E_(1,2)*E_(1,1);
                Lambda += 2.*A21*E_(1,2)*E_(2,2);

                S(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1) + A11*E_(2,2) + A14*E_(0,2) + A19*E_(1,2))*std::exp(Lambda);
                S(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                S(0,2) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                S(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                S(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1) + A12*E_(2,2) + A15*E_(0,2) + A20*E_(1,2))*std::exp(Lambda);
                S(1,2) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                S(2,0) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                S(2,1) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                S(2,2) += a*(A7*E_(0,1) + A10*E_(2,2) + A11*E_(0,0) + A12*E_(1,1) + A16*E_(0,2) + A12*E_(2,3))*std::exp(Lambda);                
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

// Explicit instantiations for 2-D
template void CalcFungEringenFDUnsymCauchyStress<2>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma);

// Explicit instantiation for 3-D
template void CalcFungEringenFDUnsymCauchyStress<3>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma);

template<int dim>
void CalcFungEringenFDSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& s)
{
    int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == s.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == s.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), E_(dim), Sigma(dim), Eps(dim), dNdeta_u, dNdx_u, Pi(dim), s_(dim);
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    s = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int u_dof = FE_u->GetDof();

        dNdeta_u.SetSize(u_dof, dim);
        dNdx_u.SetSize(u_dof, dim);
        u_vdofs.SetSize(dim*u_dof);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int phi_dof = FE_phi->GetDof();

        N_phi.SetSize(phi_dof);
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*FE_u->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcShape(int_point, N_phi);

            a = MicroMat.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = MicroMat.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            if constexpr (dim == 3)
            {
                A7 = MicroMat.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = MicroMat.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = MicroMat.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = MicroMat.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = MicroMat.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = MicroMat.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = MicroMat.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = MicroMat.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = MicroMat.GetMatProp("A21")->Eval(*Tr, int_point);
            }

            F = 0.; chi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    if (i == j) {F(i,j) += 1.;}

                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    if (i == j) {chi(i,j) += 1.;}
                }
            }

            mfem::MultAtB(F, F, E_);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E_(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E_(i,j) /= 2.;
                }
            }

            Sigma = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Sigma(i,j) += 4. * sigma_ * E_(i,j); 
                    Sigma(i,j) += (kappa + nu - sigma_) * (Eps(i,j) + Eps(j,i));

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            Sigma(i,j) += 2. * tau * E_(k,k);
                            Sigma(i,j) += (2.*eta - tau) * Eps(k,k);
                        }
                    }
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);

                Sigma(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1))*std::exp(Lambda);
                Sigma(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                Sigma(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1))*std::exp(Lambda);
                Sigma(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1))*std::exp(Lambda);
            }
            else if constexpr (dim == 3)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
                Lambda += 2.*A7*E_(0,1)*E_(2,2);
                Lambda += 2.*A8*E_(0,1)*E_(1,2);
                Lambda += 2.*A9*E_(0,1)*E_(0,2);
                Lambda += A10*std::pow(E_(2,2), 2);
                Lambda += 2.*A11*E_(0,0)*E_(2,2);
                Lambda += 2.*A12*E_(1,1)*E_(2,2);
                Lambda += A13*std::pow(E_(0,2), 2);
                Lambda += 2.*A14*E_(0,2)*E_(0,0);
                Lambda += 2.*A15*E_(0,2)*E_(1,1);
                Lambda += 2.*A16*E_(0,2)*E_(2,2);
                Lambda += 2.*A17*E_(0,2)*E_(1,2);
                Lambda += A18*std::pow(E_(1,2), 2);
                Lambda += 2.*A19*E_(1,2)*E_(0,0);
                Lambda += 2.*A20*E_(1,2)*E_(1,1);
                Lambda += 2.*A21*E_(1,2)*E_(2,2);

                Sigma(0,0) += a*(A1*E_(0,0) + A3*E_(1,1) + A5*E_(0,1) + A11*E_(2,2) + A14*E_(0,2) + A19*E_(1,2))*std::exp(Lambda);
                Sigma(0,1) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                Sigma(0,2) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                Sigma(1,0) += a*(A4*E_(0,1) + A5*E_(0,0) + A6*E_(1,1) + A7*E_(2,2) + A8*E_(1,2) + A9*E_(0,2))*std::exp(Lambda);
                Sigma(1,1) += a*(A2*E_(1,1) + A3*E_(0,0) + A6*E_(0,1) + A12*E_(2,2) + A15*E_(0,2) + A20*E_(1,2))*std::exp(Lambda);
                Sigma(1,2) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                Sigma(2,0) += a*(A9*E_(0,1) + A13*E_(0,2) + A14*E_(0,0) + A15*E_(1,1) + A16*E_(2,2) + A17*E_(1,2))*std::exp(Lambda);
                Sigma(2,1) += a*(A8*E_(0,1) + A17*E_(0,2) + A18*E_(1,2) + A19*E_(0,0) + A20*E_(1,1) + A21*E_(2,2))*std::exp(Lambda);
                Sigma(2,2) += a*(A7*E_(0,1) + A10*E_(2,2) + A11*E_(0,0) + A12*E_(1,1) + A16*E_(0,2) + A12*E_(2,3))*std::exp(Lambda);                
            }
 
            J = F.Det();
            mfem::MultABt(Sigma, F, Pi);
            mfem::Mult(F, Pi, s_);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    s[NE*(dim*i+j) + el] += s_(i,j) * int_point.weight / J;
                }
            }
        }
    }
}

// Explicit instantiation for 2-D
template void CalcFungEringenFDSymCauchyStress<2>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& s);

// Explicit instantiation for 3-D
template void CalcFungEringenFDSymCauchyStress<3>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const FungMicromorphicMaterial& MicroMat, mfem::GridFunction& s);

template<int dim>
double GetFDFungMicromorphicHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                            const FungMicromorphicMaterial& MicroMat)
{
    int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    double ip_free_energy, total_free_energy = 0.;

    mfem::Vector N_phi;
    mfem::DenseMatrix F(dim), chi(dim), E_(dim), Eps(dim);
    mfem::DenseMatrix dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseTensor Gamma(dim, dim, dim), Grad_phi(dim, dim, dim);
    mfem::Array<int> u_vdofs, phi_vdofs;

    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int dof_u = FE_u->GetDof();

        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);
        u_vdofs.SetSize(dim*dof_u);
        u.FESpace()->GetElementVDofs(el, u_vdofs);

        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int dof_phi = FE_phi->GetDof();

        dNdeta_phi.SetSize(dof_phi, dim);
        dNdx_phi.SetSize(dof_phi, dim);
        N_phi.SetSize(dof_phi);
        phi_vdofs.SetSize(dim*dim*dof_phi);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            
            FE_phi->CalcShape(int_point, N_phi);
            FE_phi->CalcDShape(int_point, dNdeta_phi);
            mfem::Mult(dNdeta_phi, Tr->InverseJacobian(), dNdx_phi);

            a = MicroMat.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = MicroMat.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = MicroMat.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = MicroMat.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = MicroMat.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = MicroMat.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = MicroMat.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);
            tau1 = MicroMat.GetMatProp("tau1")->Eval(*Tr, int_point);
            tau2 = MicroMat.GetMatProp("tau2")->Eval(*Tr, int_point);
            tau3 = MicroMat.GetMatProp("tau3")->Eval(*Tr, int_point);
            tau4 = MicroMat.GetMatProp("tau4")->Eval(*Tr, int_point);
            tau5 = MicroMat.GetMatProp("tau5")->Eval(*Tr, int_point);
            tau6 = MicroMat.GetMatProp("tau6")->Eval(*Tr, int_point);
            tau7 = MicroMat.GetMatProp("tau7")->Eval(*Tr, int_point);
            tau8 = MicroMat.GetMatProp("tau8")->Eval(*Tr, int_point);
            tau9 = MicroMat.GetMatProp("tau9")->Eval(*Tr, int_point);
            tau10 = MicroMat.GetMatProp("tau10")->Eval(*Tr, int_point);
            tau11 = MicroMat.GetMatProp("tau11")->Eval(*Tr, int_point);

            F = 0.; chi = 0.; Grad_phi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }

                    for (int A=0; A<dof_phi; A++)
                    {
                        chi(i,j) += N_phi(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        for (int k=0; k<dim; k++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        }
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                        chi(i,j) += 1.;
                    }
                }
            }

            mfem::MultAtB(F, F, E_);
            mfem::MultAtB(F, chi, Eps);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    if (i == j) 
                    {
                        E_(i,j) -= 1.;
                        Eps(i,j) -= 1.;
                    }
                    E_(i,j) /= 2.;
                }
            }

            Gamma = 0.;
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            Gamma(i,j,k) += F(p,i) * Grad_phi(p,j,k);
                        }
                    }
                }
            }

            if constexpr (dim == 2)
            {
                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
            }
            else if constexpr (dim == 3)
            {
                A7 = MicroMat.GetMatProp("A7")->Eval(*Tr, int_point);
                A8 = MicroMat.GetMatProp("A8")->Eval(*Tr, int_point);
                A9 = MicroMat.GetMatProp("A9")->Eval(*Tr, int_point);
                A10 = MicroMat.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = MicroMat.GetMatProp("A11")->Eval(*Tr, int_point);
                A12 = MicroMat.GetMatProp("A12")->Eval(*Tr, int_point);
                A13 = MicroMat.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = MicroMat.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = MicroMat.GetMatProp("A15")->Eval(*Tr, int_point);
                A16 = MicroMat.GetMatProp("A16")->Eval(*Tr, int_point);
                A17 = MicroMat.GetMatProp("A17")->Eval(*Tr, int_point);
                A18 = MicroMat.GetMatProp("A18")->Eval(*Tr, int_point);
                A19 = MicroMat.GetMatProp("A19")->Eval(*Tr, int_point);
                A20 = MicroMat.GetMatProp("A20")->Eval(*Tr, int_point);
                A21 = MicroMat.GetMatProp("A21")->Eval(*Tr, int_point);

                Lambda = A1*std::pow(E_(0,0), 2);
                Lambda += A2*std::pow(E_(1,1), 2);
                Lambda += 2.*A3*E_(0,0)*E_(1,1);
                Lambda += A4*std::pow(E_(0,1), 2);
                Lambda += 2.*A5*E_(0,1)*E_(0,0);
                Lambda += 2.*A6*E_(0,1)*E_(1,1);
                Lambda += 2.*A7*E_(0,1)*E_(2,2);
                Lambda += 2.*A8*E_(0,1)*E_(1,2);
                Lambda += 2.*A9*E_(0,1)*E_(0,2);
                Lambda += A10*std::pow(E_(2,2), 2);
                Lambda += 2.*A11*E_(0,0)*E_(2,2);
                Lambda += 2.*A12*E_(1,1)*E_(2,2);
                Lambda += A13*std::pow(E_(0,2), 2);
                Lambda += 2.*A14*E_(0,2)*E_(0,0);
                Lambda += 2.*A15*E_(0,2)*E_(1,1);
                Lambda += 2.*A16*E_(0,2)*E_(2,2);
                Lambda += 2.*A17*E_(0,2)*E_(1,2);
                Lambda += A18*std::pow(E_(1,2), 2);
                Lambda += 2.*A19*E_(1,2)*E_(0,0);
                Lambda += 2.*A20*E_(1,2)*E_(1,1);
                Lambda += 2.*A21*E_(1,2)*E_(2,2);
            }

            ip_free_energy = (a/2.)*(std::exp(Lambda) - 1.);

            for (int k=0; k<dim; k++)
            {
                for (int l=0; l<dim; l++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            ip_free_energy += Eps(k,l) * (eta-tau)*(k==l)*(m==n) * Eps(m,n) / 2.;
                            ip_free_energy += Eps(k,l) * (kappa-sigma)*(k==m)*(l==n) * Eps(m,n) / 2.;
                            ip_free_energy += Eps(k,l) * (nu-sigma)*(k==n)*(l==m) * Eps(m,n) / 2.;

                            for (int p=0; p<dim; p++)
                            {
                                for (int q=0; q<dim; q++)
                                {
                                    ip_free_energy += Gamma(k,l,m) * tau1*(k==l)*(m==n)*(p==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau1*(k==q)*(l==m)*(n==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau2*(k==l)*(m==p)*(n==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau2*(k==m)*(l==q)*(n==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau3*(k==l)*(m==q)*(n==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau4*(k==n)*(l==m)*(p==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau5*(k==m)*(l==n)*(p==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau5*(k==p)*(l==m)*(n==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau6*(k==m)*(l==p)*(n==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau7*(k==n)*(l==p)*(m==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau8*(k==p)*(l==q)*(m==n) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau8*(k==q)*(l==n)*(m==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau9*(k==n)*(l==q)*(m==p) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau10*(k==p)*(l==n)*(m==q) * Gamma(n,p,q) / 2.;
                                    ip_free_energy += Gamma(k,l,m) * tau11*(k==q)*(l==p)*(m==n) * Gamma(n,p,q) / 2.;
                                }
                            }

                            ip_free_energy += E_(k,l) * tau*(k==l)*(m==n) * Eps(m,n);
                            ip_free_energy += E_(k,l) * sigma*((k==m)*(l==n) + (k==n)*(l==m)) * Eps(m,n);
                        }
                    }
                }
            }
            total_free_energy += ip_free_energy * int_point.weight * Tr->Weight();
        }
    }

    return total_free_energy;
}

// Explicit instantiation for 2-D
template double GetFDFungMicromorphicHelmholtzEnergy<2>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                        const FungMicromorphicMaterial& MicroMat);

// Explicit instantiation for 3-D
template double GetFDFungMicromorphicHelmholtzEnergy<3>(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                        const FungMicromorphicMaterial& MicroMat);
