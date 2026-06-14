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

    mfem::DenseMatrix dNdeta, dNdx, Gradu(dim);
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
            
            Gradu = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int A=0; A<dof; A++)
                    {
                        Gradu(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    E[el+(dim*i+j)*NE] += (Gradu(i,j) + Gradu(j,i))*int_point.weight/2.;
                    for (int k=0; k<dim; k++)
                    {
                        E[el+(dim*i+j)*NE] += Gradu(k,i)*Gradu(k,j)*int_point.weight/2.;
                    }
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

    int idx_ij;
    double mu_ip, lambda_ip, eps_trace;

    sigma = 0.;
    for (int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = eps.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = eps.FESpace()->GetElementTransformation(el);

        // Evaluate trace of the strain
        eps_trace = 0.;
        for (int k=0; k<dim; k++) {eps_trace += eps[NE*(dim*k+k)+el];}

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
                        sigma[idx_ij] += lambda_ip * eps_trace * int_point.weight;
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

    // Check that u, phi, and Eps are defined on the same mesh.
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx, Gradu(dim), phi_(dim);
    mfem::Vector N;
    mfem::Array<int> u_vdofs, phi_vdofs;

    Eps = 0.;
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
            
            Gradu = 0.;
            phi_ = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int A=0; A<dof_u; A++)
                    {
                        Gradu(i,j) += dNdx(A,j) * u[u_vdofs[A+i*dof_u]];
                    }
                    for(int A=0; A<dof_phi; A++)
                    {
                        phi_(i,j) += N(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                    }
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    Eps[el+(dim*i+j)*NE] += (phi_(i,j) + Gradu(j,i)) * int_point.weight;
                    for (int k=0; k<dim; k++)
                    {
                        Eps[el+(dim*i+j)*NE] += Gradu(k,i) * phi_(k,j) * int_point.weight;
                    }
                }
            }
        }
    }
}

void CalcEringenFDDoubleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, mfem::GridFunction& Gamma)
{
    int NE = phi.FESpace()->GetNE();
    int dim = phi.FESpace()->GetMesh()->SpaceDimension();

    // Check that phi and K are defined on the same mesh.
    MFEM_VERIFY(NE == Gamma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Gamma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    mfem::DenseMatrix dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi, Gradu(dim);
    mfem::DenseTensor Gradphi(dim, dim, dim);
    mfem::Array<int> u_vdofs, phi_vdofs;
    int idx_Gamma, idx_phi;
    
    Gamma = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int dof_u = FE_u->GetDof();
        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int dof_phi = FE_phi->GetDof();

        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);
        u_vdofs.SetSize(dim*dof_u);
        dNdeta_phi.SetSize(dof_phi, dim);
        dNdx_phi.SetSize(dof_phi, dim);
        phi_vdofs.SetSize(dim*dim*dof_phi);

        u.FESpace()->GetElementVDofs(el, u_vdofs);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        int order = std::max(FE_u->GetOrder(), FE_phi->GetOrder());
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE_u->GetGeomType(), 2*order);
        mfem::ElementTransformation *Tr = phi.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE_u->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, Tr->InverseJacobian(), dNdx_u);
            FE_phi->CalcDShape(int_point, dNdeta_phi);
            mfem::Mult(dNdeta_phi, Tr->InverseJacobian(), dNdx_phi);
            
            Gradu = 0.;
            Gradphi = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for (int A=0; A<dof_u; A++)
                    {
                        Gradu(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }
                    
                    idx_phi = dim*i+j;
                    for(int k=0; k<dim; k++)
                    {
                        for(int A=0; A<dof_phi; A++)
                        {
                            Gradphi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+idx_phi*dof_phi]];
                        }
                    }
                }
            }

            for (int i=0; i<dim; i++)
            {    
                for (int j=0; j<dim; j++)
                {
                    idx_phi = dim*i+j;
                    for (int k=0; k<dim; k++)
                    {
                        idx_Gamma = dim*dim*i+dim*j+k;
                        Gamma[el+idx_Gamma*NE] += Gradphi(i,j,k) * int_point.weight;
                        
                        for (int m=0; m<dim; m++)
                        {
                            Gamma[el+idx_Gamma*NE] += Gradu(m,i) * Gradphi(m,j,k) * int_point.weight;
                        }
                    }
                }
            }
        }
    }
}

void CalcEringenFDUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                    const mfem::GridFunction& Eps, const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& sigma)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u, E, Eps, and sigma are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double lambda, mu, eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), S(dim), dNdeta, dNdx, tmp1(dim), tmp2(dim);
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

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.;
            S = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }

                    S(i,j) += 2. * (mu + sigma_) * E[idx_ij]; 
                    S(i,j) += kappa * Eps[idx_ij];
                    S(i,j) += nu * Eps[idx_ji];

                    if(i == j)
                    {
                        S(i,j) += (lambda + tau) * E_trace;
                        S(i,j) += eta * Eps_trace;
                    }
                }
            }

            J = F.Det();
            mfem::MultABt(S, F, tmp1);
            mfem::Mult(F, tmp1, tmp2);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    sigma[idx_ij] += tmp2(i,j)*int_point.weight/J;
                }
            }
        }
    }
}

void CalcEringenFDSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                    const mfem::GridFunction& Eps, const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& s)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u, E, Eps, and sigma are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == s.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == s.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double lambda, mu, eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), Sigma(dim), dNdeta, dNdx, tmp1(dim), tmp2(dim);
    mfem::Array<int> vdofs;
    
    s = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k];
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.;
            Sigma = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }

                    Sigma(i,j) += 2. * (mu + 2.*sigma_) * E[idx_ij]; 
                    Sigma(i,j) += (kappa + nu - sigma_) * (Eps[idx_ij] + Eps[idx_ji]);

                    if(i == j)
                    {
                        Sigma(i,j) += (lambda + 2.*tau) * E_trace;
                        Sigma(i,j) += (2.*eta - tau) * Eps_trace;
                    }
                }
            }

            J = F.Det();

            mfem::MultABt(Sigma, F, tmp1);
            mfem::Mult(F, tmp1, tmp2);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    s[idx_ij] += tmp2(i,j)*int_point.weight/J;
                }
            }
        }
    }
}

void CalcEringenFDUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                    const mfem::GridFunction& Eps, const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& P_unsym)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u, E, Eps, and P_unsym are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == P_unsym.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == P_unsym.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double lambda, mu, eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), S(dim), dNdeta, dNdx, tmp1(dim);
    mfem::Array<int> vdofs;
    
    P_unsym = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.;
            S = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }

                    S(i,j) += 2. * (mu + sigma_) * E[idx_ij]; 
                    S(i,j) += kappa * Eps[idx_ij];
                    S(i,j) += nu * Eps[idx_ji];

                    if(i == j)
                    {
                        S(i,j) += (lambda + tau) * E_trace;
                        S(i,j) += eta * Eps_trace;
                    }
                }
            }

            mfem::MultABt(S, F, tmp1);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    P_unsym[idx_ij] += tmp1(i,j)*int_point.weight;
                }
            }
        }
    }
}

void CalcEringenFDSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                    const mfem::GridFunction& Eps, const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& P_sym)
{
    int NE = u.FESpace()->GetNE();
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u, E, Eps, and _sym are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == P_sym.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == P_sym.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double lambda, mu, eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), Sigma(dim), dNdeta, dNdx, tmp1(dim);
    mfem::Array<int> vdofs;
    
    P_sym = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k];
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            lambda = MicroMat.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = MicroMat.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = MicroMat.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = MicroMat.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = MicroMat.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = MicroMat.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = MicroMat.GetMatProp("sigma")->Eval(*Tr, int_point);

            F = 0.;
            Sigma = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }

                    Sigma(i,j) += 2. * (mu + 2.*sigma_) * E[idx_ij]; 
                    Sigma(i,j) += (kappa + nu - sigma_) * (Eps[idx_ij] + Eps[idx_ji]);

                    if(i == j)
                    {
                        Sigma(i,j) += (lambda + 2.*tau) * E_trace;
                        Sigma(i,j) += (2.*eta - tau) * Eps_trace;
                    }
                }
            }

            mfem::MultABt(Sigma, F, tmp1);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    P_sym[idx_ij] += tmp1(i,j)*int_point.weight;
                }
            }
        }
    }
}

void CalcEringenFDDoubleStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                const mfem::GridFunction& Gamma, const IsotropicMicromorphicMaterial& MicroMat,
                                mfem::GridFunction& m)
{
    int NE = u.FESpace()->GetNE(); 
    int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u, phi, Gamma, and m are defined on the same mesh.
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Gamma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Gamma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == m.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == m.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_kij;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11, J;
    mfem::Vector Gamma_pip(dim), Gamma_ppi(dim), Gamma_ipp(dim), N_phi;
    mfem::DenseMatrix F(dim), chi(dim), dNdeta_u, dNdx_u;
    mfem::DenseTensor M(dim, dim, dim), tmp1(dim, dim, dim), tmp2(dim, dim, dim);
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    m = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE_u = u.FESpace()->GetFE(el);
        int dof_u = FE_u->GetDof();
        const mfem::FiniteElement *FE_phi = phi.FESpace()->GetFE(el);
        int dof_phi = FE_phi->GetDof();

        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);
        u_vdofs.SetSize(dim*dof_u);
        N_phi.SetSize(dof_phi);
        phi_vdofs.SetSize(dim*dim*dof_phi);

        u.FESpace()->GetElementVDofs(el, u_vdofs);
        phi.FESpace()->GetElementVDofs(el, phi_vdofs);

        Gamma_pip = 0.;
        Gamma_ppi = 0.;
        Gamma_ipp = 0.;
        for(int i=0; i<dim; i++)
        {
            for(int p=0; p<dim; p++)
            {
                Gamma_pip(i) += Gamma[NE*(dim*dim*p+dim*i+p)+el];
                Gamma_ppi(i) += Gamma[NE*(dim*dim*p+dim*p+i)+el];
                Gamma_ipp(i) += Gamma[NE*(dim*dim*i+dim*p+p)+el];
            }
        }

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

            F = 0.;
            chi = 0.;
            M = 0.;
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
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                        chi(i,j) += 1.;
                    }

                    for(int k=0; k<dim; k++)
                    {
                        idx_kij = NE*(dim*dim*k+dim*i+j)+el;
                    
                        M(k,i,j) += tau7 * Gamma[NE*(dim*dim*i+dim*j+k)+el];
                        M(k,i,j) += tau8 * Gamma[NE*(dim*dim*j+dim*k+i)+el];
                        M(k,i,j) += tau8 * Gamma[idx_kij];
                        M(k,i,j) += tau9 * Gamma[NE*(dim*dim*i+dim*k+j)+el];
                        M(k,i,j) += tau10 * Gamma[NE*(dim*dim*j+dim*i+k)+el];
                        M(k,i,j) += tau11 * Gamma[NE*(dim*dim*k+dim*j+i)+el];

                        if(i == j)
                        {
                            M(k,i,j) += Gamma_ipp(k) * tau1;
                            M(k,i,j) += Gamma_pip(k) * tau2;
                            M(k,i,j) += Gamma_ppi(k) * tau3;
                        }
                        if(j == k)
                        {
                            M(k,i,j) += Gamma_ppi(i) * tau1;
                            M(k,i,j) += Gamma_ipp(i) * tau4;
                            M(k,i,j) += Gamma_pip(i) * tau5;
                        }
                        if(i == k)
                        {
                            M(k,i,j) += Gamma_ppi(j) * tau2;
                            M(k,i,j) += Gamma_ipp(j) * tau5;
                            M(k,i,j) += Gamma_pip(j) * tau6;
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
                            tmp1(k,n,p) += F(k,q)*M(q,n,p);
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
                            tmp2(k,i,p) += F(i,n)*tmp1(k,n,p);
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
                            tmp1(k,i,j) += tmp2(k,i,p)*chi(j,p);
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
                        idx_kij = NE*(dim*dim*k+dim*i+j) + el;
                        m[idx_kij] += tmp1(k,i,j)*int_point.weight/J;
                    }
                }
            }
        }
    }
}

double GetFDIsotropicMicromorphicHelmholtzEnergy(const mfem::GridFunction& E, const mfem::GridFunction& Eps, 
                                                    const mfem::GridFunction& Gamma, 
                                                    const IsotropicMicromorphicMaterial &MicroMat)
{
    int NE = E.FESpace()->GetNE();
    int dim = E.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Gamma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Gamma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double lambda, mu, eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    double ip_free_energy, total_free_energy = 0.;
    mfem::DenseMatrix E_(dim), Eps_(dim);
    mfem::DenseTensor Gamma_(dim, dim, dim);
    int idx_ij;
    
    for (int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = E.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = E.FESpace()->GetElementTransformation(el);

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                idx_ij = NE*(dim*i+j) + el;
                E_(i,j) = E[idx_ij];
                Eps_(i,j) = Eps[idx_ij];
                
                for (int k=0; k<dim; k++)
                {
                    Gamma_(i,j,k) = Gamma[NE*(dim*dim*i+dim*j+k) + el];
                }
            }
        }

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
        
            ip_free_energy = 0.;
            for (int k=0; k<dim; k++)
            {
                for (int l=0; l<dim; l++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            ip_free_energy += E_(k,l) * lambda*(k==l)*(m==n) * E_(m,n) / 2.;
                            ip_free_energy += E_(k,l) * mu*((k==m)*(l==n) + (k==n)*(l==n)) * E_(m,n) / 2.;

                            ip_free_energy += Eps_(k,l) * (eta-tau)*(k==l)*(m==n) * Eps_(m,n) / 2.;
                            ip_free_energy += Eps_(k,l) * (kappa-sigma)*(k==m)*(l==n) * Eps_(m,n) / 2.;
                            ip_free_energy += Eps_(k,l) * (nu-sigma)*(k==n)*(l==m) * Eps_(m,n) / 2.;

                            for (int p=0; p<dim; p++)
                            {
                                for (int q=0; q<dim; q++)
                                {
                                    ip_free_energy += Gamma_(k,l,m) * tau1*(k==l)*(m==n)*(p==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau1*(k==q)*(l==m)*(n==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau2*(k==l)*(m==p)*(n==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau2*(k==m)*(l==q)*(n==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau3*(k==l)*(m==q)*(n==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau4*(k==n)*(l==m)*(p==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau5*(k==m)*(l==n)*(p==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau5*(k==p)*(l==m)*(n==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau6*(k==m)*(l==p)*(n==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau7*(k==n)*(l==p)*(m==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau8*(k==p)*(l==q)*(m==n) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau8*(k==q)*(l==n)*(m==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau9*(k==n)*(l==q)*(m==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau10*(k==p)*(l==n)*(m==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau11*(k==q)*(l==p)*(m==n) * Gamma_(n,p,q) / 2.;
                                }
                            }

                            ip_free_energy += E_(k,l) * tau*(k==l)*(m==n) * Eps_(m,n);
                            ip_free_energy += E_(k,l) * sigma*((k==m)*(l==n) + (k==n)*(l==m)) * Eps_(m,n);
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
void CalcFungEringenFDUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                            const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                            mfem::GridFunction& sigma)
{
    int NE = u.FESpace()->GetNE();

    // Check that u, E, Eps, and sigma are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sigma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sigma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), E_(dim), S(dim), dNdeta, dNdx, tmp1(dim), tmp2(dim);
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

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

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

            F = 0.;
            E_ = 0.;
            S = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }
                    
                    E_(i,j) = E[idx_ij];

                    S(i,j) += 2. * sigma_ * E[idx_ij]; 
                    S(i,j) += kappa * Eps[idx_ij];
                    S(i,j) += nu * Eps[idx_ji];

                    if(i == j)
                    {
                        S(i,j) += tau * E_trace;
                        S(i,j) += eta * Eps_trace;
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
            mfem::MultABt(S, F, tmp1);
            mfem::Mult(F, tmp1, tmp2);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    sigma[idx_ij] += tmp2(i,j)*int_point.weight/J;
                }
            }
        }
    }    
}

// Explicit instantiations for 2-D
template void CalcFungEringenFDUnsymCauchyStress<2>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                    const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                    mfem::GridFunction& sigma);

// Explicit instantiation for 3-D
template void CalcFungEringenFDUnsymCauchyStress<3>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                    const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                    mfem::GridFunction& sigma);

template<int dim>
void CalcFungEringenFDSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                        const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& s)
{
    int NE = u.FESpace()->GetNE();

    // Check that u, E, Eps, and sigma are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == s.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == s.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), E_(dim), Sigma(dim), dNdeta, dNdx, tmp1(dim), tmp2(dim);
    mfem::Array<int> vdofs;
    
    s = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k];
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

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

            F = 0.;
            E_ = 0.;
            Sigma = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }

                    E_(i,j) = E[idx_ij];

                    Sigma(i,j) += 4. * sigma_ * E[idx_ij]; 
                    Sigma(i,j) += (kappa + nu - sigma_) * (Eps[idx_ij] + Eps[idx_ji]);

                    if(i == j)
                    {
                        Sigma(i,j) += 2. * tau * E_trace;
                        Sigma(i,j) += (2.*eta - tau) * Eps_trace;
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

            mfem::MultABt(Sigma, F, tmp1);
            mfem::Mult(F, tmp1, tmp2);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    s[idx_ij] += tmp2(i,j)*int_point.weight/J;
                }
            }
        }
    }
}

// Explicit instantiation for 2-D
template void CalcFungEringenFDSymCauchyStress<2>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                    const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                    mfem::GridFunction& s);

// Explicit instantiation for 3-D
template void CalcFungEringenFDSymCauchyStress<3>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                    const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                    mfem::GridFunction& s);

template<int dim>
void CalcFungEringenFDUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                        const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& P_unsym)
{
    int NE = u.FESpace()->GetNE();

    // Check that u, E, Eps, and P_unsym are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == P_unsym.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == P_unsym.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), E_(dim), S(dim), dNdeta, dNdx, tmp1(dim);
    mfem::Array<int> vdofs;
    
    P_unsym = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k]; 
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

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

            F = 0.;
            E_ = 0.;
            S = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }
                    
                    E_(i,j) = E[idx_ij];

                    S(i,j) += 2. * sigma_ * E[idx_ij]; 
                    S(i,j) += kappa * Eps[idx_ij];
                    S(i,j) += nu * Eps[idx_ji];

                    if(i == j)
                    {
                        S(i,j) += tau * E_trace;
                        S(i,j) += eta * Eps_trace;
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

            mfem::MultABt(S, F, tmp1);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    P_unsym[idx_ij] += tmp1(i,j)*int_point.weight;
                }
            }
        }
    }    
}

// Explicit instantiations for 2-D
template void CalcFungEringenFDUnsymPK1Stress<2>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                    const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                    mfem::GridFunction& P_unsym);

// Explicit instantiation for 3-D
template void CalcFungEringenFDUnsymPK1Stress<3>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                    const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                    mfem::GridFunction& P_unsym);

template<int dim>
void CalcFungEringenFDSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                    const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& P_sym)
{
    int NE = u.FESpace()->GetNE();

    // Check that u, E, Eps, and P_sym are defined on the same mesh.
    MFEM_VERIFY(NE == E.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == E.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == P_sym.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == P_sym.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int idx_ij, idx_ji, idx_k;
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, E_trace, Eps_trace, J;
    mfem::DenseMatrix F(dim), E_(dim), Sigma(dim), dNdeta, dNdx, tmp1(dim);
    mfem::Array<int> vdofs;
    
    P_sym = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = u.FESpace()->GetFE(el);
        int dof = FE->GetDof();

        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        vdofs.SetSize(dim*dof);

        u.FESpace()->GetElementVDofs(el, vdofs);

        E_trace = 0.;
        Eps_trace = 0.;
        for(int k=0; k<dim; k++)
        {
            idx_k = NE*(dim*k+k)+el;
            E_trace += E[idx_k];
            Eps_trace += Eps[idx_k];
        }

        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = u.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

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

            F = 0.;
            E_ = 0.;
            Sigma = 0.;
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;

                    for (int A=0; A<dof; A++)
                    {
                        F(i,j) += dNdx(A,j) * u[vdofs[A+i*dof]];
                    }

                    if (i == j)
                    {
                        F(i,j) += 1.;
                    }

                    E_(i,j) = E[idx_ij];

                    Sigma(i,j) += 4. * sigma_ * E[idx_ij]; 
                    Sigma(i,j) += (kappa + nu - sigma_) * (Eps[idx_ij] + Eps[idx_ji]);

                    if(i == j)
                    {
                        Sigma(i,j) += 2. * tau * E_trace;
                        Sigma(i,j) += (2.*eta - tau) * Eps_trace;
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

            mfem::MultABt(Sigma, F, tmp1);

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    P_sym[idx_ij] += tmp1(i,j)*int_point.weight;
                }
            }
        }
    }
}

// Explicit instantiation for 2-D
template void CalcFungEringenFDSymPK1Stress<2>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                mfem::GridFunction& P_sym);

// Explicit instantiation for 3-D
template void CalcFungEringenFDSymPK1Stress<3>(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                                const mfem::GridFunction& Eps, const FungMicromorphicMaterial& MicroMat, 
                                                mfem::GridFunction& P_sym);

template<int dim> 
double GetFDFungMicromorphicHelmholtzEnergy(const mfem::GridFunction& E, const mfem::GridFunction& Eps,
                                            const mfem::GridFunction& Gamma, 
                                            const FungMicromorphicMaterial& MicroMat)
{
    int NE = E.FESpace()->GetNE();

    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == Gamma.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Gamma.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    double ip_free_energy, total_free_energy = 0.;
    mfem::DenseMatrix E_(dim), Eps_(dim);
    mfem::DenseTensor Gamma_(dim, dim, dim);
    int idx_ij;

    for (int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = E.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = E.FESpace()->GetElementTransformation(el);

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                idx_ij = NE*(dim*i+j) + el;
                E_(i,j) = E[idx_ij];
                Eps_(i,j) = Eps[idx_ij];
                
                for (int k=0; k<dim; k++)
                {
                    Gamma_(i,j,k) = Gamma[NE*(dim*dim*i+dim*j+k) + el];
                }
            }
        }

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
        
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
                            ip_free_energy += Eps_(k,l) * (eta-tau)*(k==l)*(m==n) * Eps_(m,n) / 2.;
                            ip_free_energy += Eps_(k,l) * (kappa-sigma)*(k==m)*(l==n) * Eps_(m,n) / 2.;
                            ip_free_energy += Eps_(k,l) * (nu-sigma)*(k==n)*(l==m) * Eps_(m,n) / 2.;

                            for (int p=0; p<dim; p++)
                            {
                                for (int q=0; q<dim; q++)
                                {
                                    ip_free_energy += Gamma_(k,l,m) * tau1*(k==l)*(m==n)*(p==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau1*(k==q)*(l==m)*(n==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau2*(k==l)*(m==p)*(n==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau2*(k==m)*(l==q)*(n==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau3*(k==l)*(m==q)*(n==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau4*(k==n)*(l==m)*(p==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau5*(k==m)*(l==n)*(p==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau5*(k==p)*(l==m)*(n==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau6*(k==m)*(l==p)*(n==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau7*(k==n)*(l==p)*(m==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau8*(k==p)*(l==q)*(m==n) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau8*(k==q)*(l==n)*(m==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau9*(k==n)*(l==q)*(m==p) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau10*(k==p)*(l==n)*(m==q) * Gamma_(n,p,q) / 2.;
                                    ip_free_energy += Gamma_(k,l,m) * tau11*(k==q)*(l==p)*(m==n) * Gamma_(n,p,q) / 2.;
                                }
                            }

                            ip_free_energy += E_(k,l) * tau*(k==l)*(m==n) * Eps_(m,n);
                            ip_free_energy += E_(k,l) * sigma*((k==m)*(l==n) + (k==n)*(l==m)) * Eps_(m,n);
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
template double GetFDFungMicromorphicHelmholtzEnergy<2>(const mfem::GridFunction& E, const mfem::GridFunction& Eps,
                                                        const mfem::GridFunction& Gamma, 
                                                        const FungMicromorphicMaterial& MicroMat);

// Explicit instantiation for 3-D
template double GetFDFungMicromorphicHelmholtzEnergy<3>(const mfem::GridFunction& E, const mfem::GridFunction& Eps,
                                                        const mfem::GridFunction& Gamma, 
                                                        const FungMicromorphicMaterial& MicroMat);
