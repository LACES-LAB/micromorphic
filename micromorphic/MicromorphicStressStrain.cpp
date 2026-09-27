#include "MicromorphicStressStrain.hpp"

void CalcDisplacementGradient(const mfem::GridFunction& u, mfem::GridFunction& Grad_u)
{
    const int NE = u.FESpace()->GetNE();
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

    // Check that u and grad_u are defined on the same mesh.
    MFEM_VERIFY(NE == Grad_u.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Grad_u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx;
    mfem::Array<int> vdofs;
    
    Grad_u = 0.;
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
                        Grad_u[el+(dim*i+j)*NE] += int_point.weight * dNdx(k,j) * u[vdofs[k+i*dof]];
                    }
                }
            }
        }
    }
}

void CalcLinearStrain(const mfem::GridFunction& u, mfem::GridFunction& eps)
{
    const int NE = u.FESpace()->GetNE();
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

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
    const int NE = u.FESpace()->GetNE();
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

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

void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress)
{       
    const int NE = sigma.FESpace()->GetNE();
    const int dim = sigma.FESpace()->GetMesh()->SpaceDimension();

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

template<LinearFormulation form>
void CalcMicromorphicLinearRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            mfem::GridFunction& relative_strain)
{
    const int NE = u.FESpace()->GetNE();
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();
    int I;

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == relative_strain.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == relative_strain.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Vector N;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    relative_strain = 0.;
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
                    I = el+(dim*i+j)*NE;
                    if constexpr (form == LinearFormulation::Mindlin)
                    {
                        for(int A=0; A<dof_u; A++)
                        {
                            relative_strain[I] += int_point.weight * dNdx(A,j) * u[u_vdofs[A+i*dof_u]];
                        }
                        for(int B=0; B<dof_phi; B++)
                        {
                            relative_strain[I] -= int_point.weight * N(B) * phi[phi_vdofs[B+(dim*i+j)*dof_phi]];
                        }
                    }
                    else if constexpr (form == LinearFormulation::Eringen)
                    {
                        for(int A=0; A<dof_u; A++)
                        {
                            relative_strain[I] += int_point.weight * dNdx(A,i) * u[u_vdofs[A+j*dof_u]];
                        }
                        for(int B=0; B<dof_phi; B++)
                        {
                            relative_strain[I] += int_point.weight * N(B) * phi[phi_vdofs[B+(dim*i+j)*dof_phi]];
                        }
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicLinearRelativeStrain<LinearFormulation::Mindlin>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, mfem::GridFunction& relative_strain);

template void CalcMicromorphicLinearRelativeStrain<LinearFormulation::Eringen>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, mfem::GridFunction& relative_strain);

void CalcMicromorphicLinearDoubleStrain(const mfem::GridFunction& phi, mfem::GridFunction& double_strain)
{
    const int NE = phi.FESpace()->GetNE();
    const int dim = phi.FESpace()->GetMesh()->SpaceDimension();
    int I, J;

    MFEM_VERIFY(NE == double_strain.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == double_strain.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    mfem::DenseMatrix dNdeta, dNdx; 
    mfem::Array<int> vdofs;
    
    double_strain = 0.;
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
                    for(int k=0; k<dim; k++)
                    {
                        I = el+(dim*dim*i+dim*j+k)*NE;
                        for(int A=0; A<dof; A++)
                        {
                            J = A+(dim*i+j)*dof;
                            double_strain[I] += int_point.weight * dNdx(A,k) * phi[vdofs[J]];
                        }
                    }
                }
            }
        }
    }
}

template<LinearFormulation form>
void CalcMicromorphicLinearSymStress(const mfem::GridFunction& macro_strain, const mfem::GridFunction& relative_strain,
                                        const MicromorphicIsotropicMaterial& material, mfem::GridFunction& sym_stress)
{
    const int NE = macro_strain.FESpace()->GetNE();
    const int dim = macro_strain.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == relative_strain.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == relative_strain.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sym_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sym_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    int idx_ij, idx_ji, idx_kk;
    double lambda, mu, g1, g2, eta, nu, kappa, tau, sigma;
    
    sym_stress = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = sym_stress.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = sym_stress.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);

            if constexpr (form == LinearFormulation::Mindlin)
            {
                g1 = material.GetMatProp("g1")->Eval(*Tr, int_point);
                g2 = material.GetMatProp("g2")->Eval(*Tr, int_point);
            }
            else if constexpr (form == LinearFormulation::Eringen)
            {
                eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
                nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
                kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
                tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
                sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);
            }

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;
                    
                    if (form == LinearFormulation::Mindlin)
                    {
                        sym_stress[idx_ij] += 2. * mu * macro_strain[idx_ij] * int_point.weight;
                        sym_stress[idx_ij] += g2 * (relative_strain[idx_ij] + relative_strain[idx_ji]) * int_point.weight;
                        if(i == j)
                        {
                            for (int k=0; k<dim; k++)
                            {
                                idx_kk = NE*(dim*k+k)+el;
                                sym_stress[idx_ij] += lambda * macro_strain[idx_kk] * int_point.weight;
                                sym_stress[idx_ij] += g1 * relative_strain[idx_kk] * int_point.weight;
                            }
                        }
                    }
                    else if constexpr (form == LinearFormulation::Eringen)
                    {
                        sym_stress[idx_ij] += 2. * (mu + 2.*sigma) * macro_strain[idx_ij] * int_point.weight; 
                        sym_stress[idx_ij] += (kappa + nu - sigma) * relative_strain[idx_ij] * int_point.weight;
                        sym_stress[idx_ij] += (kappa + nu - sigma) * relative_strain[idx_ji] * int_point.weight;

                        if(i == j)
                        {
                            for (int k=0; k<dim; k++)
                            {
                                idx_kk = NE*(dim*k+k)+el;
                                sym_stress[idx_ij] += (lambda + 2.*tau) * macro_strain[idx_kk] * int_point.weight;
                                sym_stress[idx_ij] += (2.*eta - tau) * relative_strain[idx_kk] * int_point.weight;
                            }
                        }
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicLinearSymStress<LinearFormulation::Mindlin>(const mfem::GridFunction& macro_strain, 
                                                const mfem::GridFunction& relative_strain, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);

template void CalcMicromorphicLinearSymStress<LinearFormulation::Eringen>(const mfem::GridFunction& macro_strain, 
                                                const mfem::GridFunction& relative_strain, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);

template<LinearFormulation form>
void CalcMicromorphicLinearUnsymStress(const mfem::GridFunction& macro_strain, const mfem::GridFunction& relative_strain,
                                        const MicromorphicIsotropicMaterial& material, mfem::GridFunction& unsym_stress)
{
    const int NE = macro_strain.FESpace()->GetNE();
    const int dim = macro_strain.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == relative_strain.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == relative_strain.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == unsym_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == unsym_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    int idx_ij, idx_ji, idx_kk;
    double b1, b2, b3, g1, g2, lambda, mu, eta, nu, kappa, tau, sigma_;
    
    unsym_stress = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = unsym_stress.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = unsym_stress.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            if constexpr (form == LinearFormulation::Mindlin)
            {
                b1 = material.GetMatProp("b1")->Eval(*Tr, int_point);
                b2 = material.GetMatProp("b2")->Eval(*Tr, int_point);
                b3 = material.GetMatProp("b3")->Eval(*Tr, int_point);
                g1 = material.GetMatProp("g1")->Eval(*Tr, int_point);
                g2 = material.GetMatProp("g2")->Eval(*Tr, int_point);
            }
            else if constexpr (form == LinearFormulation::Eringen)
            {
                lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
                mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
                eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
                nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
                kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
                tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
                sigma_ = material.GetMatProp("sigma")->Eval(*Tr, int_point);
            }

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    idx_ij = NE*(dim*i+j) + el;
                    idx_ji = NE*(dim*j+i) + el;
                    
                    if constexpr (form == LinearFormulation::Mindlin)
                    {
                        unsym_stress[idx_ij] += b2 * relative_strain[idx_ij] * int_point.weight; 
                        unsym_stress[idx_ij] += b3 * relative_strain[idx_ji] * int_point.weight;
                        unsym_stress[idx_ij] += 2. * g2 * macro_strain[idx_ij] * int_point.weight;
        
                        if(i == j)
                        {
                            for (int k=0; k<dim; k++)
                            {
                                idx_kk = NE*(dim*k+k) + el;
                                unsym_stress[idx_ij] += b1 * relative_strain[idx_kk] * int_point.weight;
                                unsym_stress[idx_ij] += g1 * macro_strain[idx_kk] * int_point.weight;
                            }
                        }
                    }
                    else if constexpr (form == LinearFormulation::Eringen)
                    {
                        unsym_stress[idx_ij] += 2. * (mu + sigma_) * macro_strain[idx_ij] * int_point.weight;
                        unsym_stress[idx_ij] += kappa * relative_strain[idx_ij] * int_point.weight;
                        unsym_stress[idx_ij] += nu * relative_strain[idx_ji] * int_point.weight;

                        if(i == j)
                        {
                            for (int k=0; k<dim; k++)
                            {
                                idx_kk = NE*(dim*k+k) + el;
                                unsym_stress[idx_ij] += (lambda + tau) * macro_strain[idx_kk]  * int_point.weight;
                                unsym_stress[idx_ij] += eta * relative_strain[idx_kk] * int_point.weight;
                            }
                        }
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicLinearUnsymStress<LinearFormulation::Mindlin>(const mfem::GridFunction& macro_strain, 
                                                const mfem::GridFunction& relative_strain, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicLinearUnsymStress<LinearFormulation::Eringen>(const mfem::GridFunction& macro_strain, 
                                                const mfem::GridFunction& relative_strain, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& unsym_stress);                                     

template<LinearFormulation form>
void CalcMicromorphicLinearDoubleStress(const mfem::GridFunction& double_strain, 
                                        const MicromorphicIsotropicMaterial& material, 
                                        mfem::GridFunction& double_stress)
{
    const int NE = double_strain.FESpace()->GetNE(); 
    const int dim = double_strain.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == double_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == double_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    int I;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    double A1, A2, A3, A4, A5, A8, A10, A11, A13, A14, A15;
    
    double_stress = 0.;
    for(int el=0; el<NE; el++)
    {
        const mfem::FiniteElement *FE = double_stress.FESpace()->GetFE(el);
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        mfem::ElementTransformation *Tr = double_stress.FESpace()->GetElementTransformation(el);

        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);

            if constexpr (form == LinearFormulation::Mindlin)
            {
                A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
                A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
                A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
                A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
                A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
                A8 = material.GetMatProp("A8")->Eval(*Tr, int_point);
                A10 = material.GetMatProp("A10")->Eval(*Tr, int_point);
                A11 = material.GetMatProp("A11")->Eval(*Tr, int_point);
                A13 = material.GetMatProp("A13")->Eval(*Tr, int_point);
                A14 = material.GetMatProp("A14")->Eval(*Tr, int_point);
                A15 = material.GetMatProp("A15")->Eval(*Tr, int_point);
            }
            else if constexpr (form == LinearFormulation::Eringen)
            {
                tau1 = material.GetMatProp("tau1")->Eval(*Tr, int_point);
                tau2 = material.GetMatProp("tau2")->Eval(*Tr, int_point);
                tau3 = material.GetMatProp("tau3")->Eval(*Tr, int_point);
                tau4 = material.GetMatProp("tau4")->Eval(*Tr, int_point);
                tau5 = material.GetMatProp("tau5")->Eval(*Tr, int_point);
                tau6 = material.GetMatProp("tau6")->Eval(*Tr, int_point);
                tau7 = material.GetMatProp("tau7")->Eval(*Tr, int_point);
                tau8 = material.GetMatProp("tau8")->Eval(*Tr, int_point);
                tau9 = material.GetMatProp("tau9")->Eval(*Tr, int_point);
                tau10 = material.GetMatProp("tau10")->Eval(*Tr, int_point);
                tau11 = material.GetMatProp("tau11")->Eval(*Tr, int_point);
            }

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    for(int k=0; k<dim; k++)
                    {
                        if constexpr (form == LinearFormulation::Mindlin)
                        {
                            I = NE*(dim*dim*i+dim*j+k)+el;

                            double_stress[I] += A10 * double_strain[I] * int_point.weight;
                            double_stress[I] += A11 * double_strain[NE*(dim*dim*j+dim*k+i)+el] * int_point.weight;
                            double_stress[I] += A11 * double_strain[NE*(dim*dim*k+dim*i+j)+el] * int_point.weight;
                            double_stress[I] += A13 * double_strain[NE*(dim*dim*i+dim*k+j)+el] * int_point.weight;
                            double_stress[I] += A14 * double_strain[NE*(dim*dim*j+dim*i+k)+el] * int_point.weight;
                            double_stress[I] += A15 * double_strain[NE*(dim*dim*k+dim*j+i)+el] * int_point.weight;

                            if (i == j)
                            {
                                for (int p=0; p<dim; p++)
                                {
                                    double_stress[I] += A1 * double_strain[NE*(dim*dim*k+dim*p+p)+el] * int_point.weight; 
                                    double_stress[I] += A2 * double_strain[NE*(dim*dim*p+dim*k+p)+el] * int_point.weight; 
                                    double_stress[I] += A3 * double_strain[NE*(dim*dim*p+dim*p+k)+el] * int_point.weight;
                                }
                            }
                            if (j == k)
                            {
                                for (int p=0; p<dim; p++)
                                {
                                    double_stress[I] += A1 * double_strain[NE*(dim*dim*p+dim*p+i)+el] * int_point.weight;
                                    double_stress[I] += A4 * double_strain[NE*(dim*dim*i+dim*p+p)+el] * int_point.weight;
                                    double_stress[I] += A5 * double_strain[NE*(dim*dim*p+dim*i+p)+el] * int_point.weight;
                                }
                            }
                            if (i == k)
                            {
                                for (int p=0; p<dim; p++)
                                {
                                    double_stress[I] += A2 * double_strain[NE*(dim*dim*p+dim*p+j)+el] * int_point.weight;
                                    double_stress[I] += A5 * double_strain[NE*(dim*dim*j+dim*p+p)+el] * int_point.weight;
                                    double_stress[I] += A8 * double_strain[NE*(dim*dim*p+dim*j+p)+el] * int_point.weight;
                                }
                            }
                        }
                        else if constexpr (form == LinearFormulation::Eringen)
                        {
                            I = NE*(dim*dim*k+dim*i+j)+el;

                            double_stress[I] += tau7 * double_strain[NE*(dim*dim*i+dim*j+k)+el] * int_point.weight;
                            double_stress[I] += tau8 * double_strain[NE*(dim*dim*j+dim*k+i)+el] * int_point.weight;
                            double_stress[I] += tau8 * double_strain[I] * int_point.weight;
                            double_stress[I] += tau9 * double_strain[NE*(dim*dim*i+dim*k+j)+el] * int_point.weight;
                            double_stress[I] += tau10 * double_strain[NE*(dim*dim*j+dim*i+k)+el] * int_point.weight;
                            double_stress[I] += tau11 * double_strain[NE*(dim*dim*k+dim*j+i)+el] * int_point.weight;

                            if (i == j)
                            {
                                for (int p=0; p<dim; p++)
                                {
                                    double_stress[I] += tau1 * double_strain[NE*(dim*dim*k+dim*p+p)+el] * int_point.weight;
                                    double_stress[I] += tau2 * double_strain[NE*(dim*dim*p+dim*k+p)+el] * int_point.weight;
                                    double_stress[I] += tau3 * double_strain[NE*(dim*dim*p+dim*p+k)+el] * int_point.weight;
                                }
                            }
                            if (j == k)
                            {
                                for (int p=0; p<dim; p++)
                                {
                                    double_stress[I] += tau1 * double_strain[NE*(dim*dim*p+dim*p+i)+el] * int_point.weight;
                                    double_stress[I] += tau4 * double_strain[NE*(dim*dim*i+dim*p+p)+el] * int_point.weight;
                                    double_stress[I] += tau5 * double_strain[NE*(dim*dim*p+dim*i+p)+el] * int_point.weight;
                                }
                            }
                            if (i == k)
                            {
                                for (int p=0; p<dim; p++)
                                {
                                    double_stress[I] += tau2 * double_strain[NE*(dim*dim*p+dim*p+j)+el] * int_point.weight;
                                    double_stress[I] += tau5 * double_strain[NE*(dim*dim*j+dim*p+p)+el] * int_point.weight;
                                    double_stress[I] += tau6 * double_strain[NE*(dim*dim*p+dim*j+p)+el] * int_point.weight;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicLinearDoubleStress<LinearFormulation::Mindlin>(const mfem::GridFunction& double_strain, 
                                                const MicromorphicIsotropicMaterial& material, mfem::GridFunction& double_stress);

template void CalcMicromorphicLinearDoubleStress<LinearFormulation::Eringen>(const mfem::GridFunction& double_strain, 
                                                const MicromorphicIsotropicMaterial& material, mfem::GridFunction& double_stress);

template<NonlinearFormulation form>
void CalcMicromorphicNonlinearRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                mfem::GridFunction& Eps)
{
    const int NE = u.FESpace()->GetNE();
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == Eps.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == Eps.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    mfem::DenseMatrix F(dim), chi(dim), F_minus_chi(dim), Eps_(dim), dNdeta_u, dNdx_u;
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

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                mfem::MultAtB(F, chi, Eps_);
                for (int i=0; i<dim; i++) {Eps_(i,i) -= 1.;}
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                mfem::Add(F, chi, -1., F_minus_chi);
                mfem::MultAtB(F, F_minus_chi, Eps_);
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

template void CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Eringen>(const mfem::GridFunction& u, 
                                                        const mfem::GridFunction& phi, mfem::GridFunction& Eps);

template void CalcMicromorphicNonlinearRelativeStrain<NonlinearFormulation::Physical>(const mfem::GridFunction& u, 
                                                        const mfem::GridFunction& phi, mfem::GridFunction& Eps);

void CalcMicromorphicNonlinearDoubleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            mfem::GridFunction& Gamma)
{
    const int NE = u.FESpace()->GetNE(); 
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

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

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }
                    F(i,j) += static_cast<double>(i==j);

                    for (int k=0; k<dim; k++)
                    {
                        Grad_phi(i,j,k) = 0.;
                        for (int A=0; A<dof_phi; A++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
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
                        Gamma_(i,j,k) = 0.;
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

template<NonlinearFormulation form, StressConfiguration config>
void CalcMicromorphicIsotropicUnsymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            const MicromorphicIsotropicMaterial& material, mfem::GridFunction& unsym_stress)
{
    const int NE = u.FESpace()->GetNE();
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == unsym_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == unsym_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma, J;
    mfem::DenseMatrix F(dim), chi(dim), F_minus_chi(dim), E(dim), Eps(dim);
    mfem::DenseMatrix S(dim), P(dim), sigma_(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    unsym_stress = 0.;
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

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    F(i,j) += static_cast<double>(i==j);

                    chi(i,j) = 0.;
                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    chi(i,j) += static_cast<double>(i==j);
                }
            }

            mfem::MultAtB(F, F, E);
            for (int i=0; i<dim; i++) {E(i,i) -= 1.;}
            E *= 0.5;

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                mfem::MultAtB(F, chi, Eps);
                for (int i=0; i<dim; i++) {Eps(i,i) -= 1.;}
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                mfem::Add(F, chi, -1., F_minus_chi);
                mfem::MultAtB(F, F_minus_chi, Eps);
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) = 0.;
                    S(i,j) += 2. * (mu + sigma) * E(i,j); 

                    if constexpr (form == NonlinearFormulation::Eringen)
                    {
                        S(i,j) += kappa * Eps(i,j);
                        S(i,j) += nu * Eps(j,i);
                    }
                    else if constexpr (form == NonlinearFormulation::Physical)
                    {
                        S(i,j) += nu * Eps(i,j);
                        S(i,j) += kappa * Eps(j,i);
                    }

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
            
            if constexpr (config == StressConfiguration::PK2)
            {
                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        unsym_stress[NE*(dim*i+j) + el] += S(i,j)*int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::PK1)
            {
                mfem::MultABt(S, F, P);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        unsym_stress[NE*(dim*i+j) + el] += P(i,j)*int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::Cauchy)
            {   
                J = F.Det();
                mfem::MultABt(S, F, P);
                mfem::Mult(F, P, sigma_);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        unsym_stress[NE*(dim*i+j) + el] += sigma_(i,j)*int_point.weight/J;
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                    mfem::GridFunction& unsym_stress);

template void CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK2>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                    mfem::GridFunction& unsym_stress);

template void CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                    mfem::GridFunction& unsym_stress);

template void CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK1>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                    mfem::GridFunction& unsym_stress);

template void CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                    mfem::GridFunction& unsym_stress);

template void CalcMicromorphicIsotropicUnsymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                    mfem::GridFunction& unsym_stress);

template<NonlinearFormulation form, StressConfiguration config>
void CalcMicromorphicIsotropicSymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const MicromorphicIsotropicMaterial& material, mfem::GridFunction& sym_stress)
{
    const int NE = u.FESpace()->GetNE();
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");;
    MFEM_VERIFY(NE == sym_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sym_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), F_minus_chi(dim), E(dim), Eps(dim);
    mfem::DenseMatrix Sigma(dim), Pi(dim), s(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    sym_stress = 0.;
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

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = material.GetMatProp("sigma")->Eval(*Tr, int_point);
        
            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    F(i,j) += static_cast<double>(i==j);

                    chi(i,j) = 0.;
                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    chi(i,j) += static_cast<double>(i==j);
                }
            }

            mfem::MultAtB(F, F, E);
            for (int i=0; i<dim; i++) {E(i,i) -= 1.;}
            E *= 0.5;

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                mfem::MultAtB(F, chi, Eps);
                for (int i=0; i<dim; i++) {Eps(i,i) -= 1.;}

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        Sigma(i,j) = 0.;
                        Sigma(i,j) += 2.*(mu + 2.*sigma_) * E(i,j); 
                        Sigma(i,j) += (kappa + nu - sigma_) * (Eps(i,j) + Eps(j,i));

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
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                mfem::Add(F, chi, -1., F_minus_chi);
                mfem::MultAtB(F, F_minus_chi, Eps);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        Sigma(i,j) = 0.;
                        Sigma(i,j) += 2.*mu*E(i,j); 
                        Sigma(i,j) += sigma_*(Eps(i,j) + Eps(j,i));

                        if (i == j)
                        {
                            for (int k=0; k<dim; k++)
                            {
                                Sigma(i,j) += lambda*E(k,k);
                                Sigma(i,j) += tau*Eps(k,k);
                            }
                        }
                    }
                }
            }

            if constexpr (config == StressConfiguration::PK2)
            {
                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        sym_stress[NE*(dim*i+j)+el] += Sigma(i,j)*int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::PK1)
            {
                mfem::MultABt(Sigma, F, Pi);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        sym_stress[NE*(dim*i+j)+el] += Pi(i,j)*int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::Cauchy)
            {
                J = F.Det();
                mfem::MultABt(Sigma, F, Pi);
                mfem::Mult(F, Pi, s);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        sym_stress[NE*(dim*i+j)+el] += s(i,j)*int_point.weight/J;
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);

template void CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Physical, StressConfiguration::PK2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);

template void CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);

template void CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Physical, StressConfiguration::PK1>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);

template void CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);
    
template void CalcMicromorphicIsotropicSymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sym_stress);

template<StressConfiguration config>
void CalcMicromorphicIsotropicDoubleStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            const MicromorphicIsotropicMaterial& material, mfem::GridFunction& double_stress)
{
    const int NE = u.FESpace()->GetNE(); 
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == double_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == double_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11, J;
    mfem::Vector N_phi;
    mfem::DenseMatrix F(dim), chi(dim), dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseTensor Gamma(dim, dim, dim), Grad_phi(dim, dim, dim), M(dim, dim, dim);
    mfem::DenseTensor tmp1(dim, dim, dim), tmp2(dim, dim, dim);
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    double_stress = 0.;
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

            tau1 = material.GetMatProp("tau1")->Eval(*Tr, int_point);
            tau2 = material.GetMatProp("tau2")->Eval(*Tr, int_point);
            tau3 = material.GetMatProp("tau3")->Eval(*Tr, int_point);
            tau4 = material.GetMatProp("tau4")->Eval(*Tr, int_point);
            tau5 = material.GetMatProp("tau5")->Eval(*Tr, int_point);
            tau6 = material.GetMatProp("tau6")->Eval(*Tr, int_point);
            tau7 = material.GetMatProp("tau7")->Eval(*Tr, int_point);
            tau8 = material.GetMatProp("tau8")->Eval(*Tr, int_point);
            tau9 = material.GetMatProp("tau9")->Eval(*Tr, int_point);
            tau10 = material.GetMatProp("tau10")->Eval(*Tr, int_point);
            tau11 = material.GetMatProp("tau11")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }
                    F(i,j) += static_cast<double>(i==j);

                    chi(i,j) = 0.;
                    for (int k=0; k<dim; k++) {Grad_phi(i,j,k) = 0.;}
                    for (int A=0; A<dof_phi; A++)
                    {
                        chi(i,j) += N_phi(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        for (int k=0; k<dim; k++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        }
                    }
                    chi(i,j) += static_cast<double>(i==j);
                }
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        Gamma(i,j,k) = 0.;
                        for (int p=0; p<dim; p++)
                        {
                            Gamma(i,j,k) += F(p,i) * Grad_phi(p,j,k);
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
                        M(k,i,j) = 0.;
                        M(k,i,j) += tau7 * Gamma(i,j,k);
                        M(k,i,j) += tau8 * Gamma(j,k,i);
                        M(k,i,j) += tau8 * Gamma(k,i,j);
                        M(k,i,j) += tau9 * Gamma(i,k,j);
                        M(k,i,j) += tau10 * Gamma(j,i,k);
                        M(k,i,j) += tau11 * Gamma(k,j,i);

                        if (i == j)
                        {
                            for (int p=0; p<dim; p++)
                            {
                                M(k,i,j) += tau1 * Gamma(k,p,p);
                                M(k,i,j) += tau2 * Gamma(p,k,p);
                                M(k,i,j) += tau3 * Gamma(p,p,k);
                            }
                        }
                        
                        if (j == k)
                        {
                            for (int p=0; p<dim; p++)
                            {
                                M(k,i,j) += tau1 * Gamma(p,p,i);
                                M(k,i,j) += tau4 * Gamma(i,p,p);
                                M(k,i,j) += tau5 * Gamma(p,i,p);
                            }
                        }
                        
                        if (i == k)
                        {
                            for (int p=0; p<dim; p++)
                            {
                                M(k,i,j) += tau2 * Gamma(p,p,j);
                                M(k,i,j) += tau5 * Gamma(j,p,p);
                                M(k,i,j) += tau6 * Gamma(p,j,p);
                            }
                        }
                    }
                }
            }

            if constexpr (config == StressConfiguration::PK2)
            {
                for (int k=0; k<dim; k++)
                {
                    for (int i=0; i<dim; i++)
                    {
                        for (int j=0; j<dim; j++)
                        {
                            double_stress[NE*(dim*dim*k+dim*i+j) + el] += M(k,i,j) * int_point.weight;
                        }
                    }
                }
            }
            else if constexpr (config == StressConfiguration::PK1)
            {
                for (int i=0; i<dim; i++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            tmp1(k,i,p) = 0.;
                            for (int n=0; n<dim; n++)
                            {
                                tmp1(k,i,p) += F(i,n) * M(k,n,p);
                            }
                        }
                    }
                }

                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int i=0; i<dim; i++)
                        {
                            tmp2(k,i,j) = 0.;
                            for (int p=0; p<dim; p++)
                            {
                                tmp2(k,i,j) += tmp1(k,i,p) * chi(j,p);
                            }
                        }
                    }
                }

                for (int k=0; k<dim; k++)
                {
                    for (int i=0; i<dim; i++)
                    {
                        for (int j=0; j<dim; j++)
                        {
                            double_stress[NE*(dim*dim*k+dim*i+j) + el] += tmp2(k,i,j) * int_point.weight;
                        }
                    }
                }
            }
            else if constexpr (config == StressConfiguration::Cauchy)
            {
                for (int k=0; k<dim; k++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            tmp1(k,n,p) = 0.;
                            for (int q=0; q<dim; q++)
                            {
                                tmp1(k,n,p) += F(k,q) * M(q,n,p);
                            }
                        }
                    }
                }

                for (int i=0; i<dim; i++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            tmp2(k,i,p) = 0.;
                            for (int n=0; n<dim; n++)
                            {
                                tmp2(k,i,p) += F(i,n) * tmp1(k,n,p);
                            }
                        }
                    }
                }

                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        for (int i=0; i<dim; i++)
                        {
                            tmp1(k,i,j) = 0.;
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
                            double_stress[NE*(dim*dim*k+dim*i+j) + el] += tmp1(k,i,j) * int_point.weight / J;
                        }
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicIsotropicDoubleStress<StressConfiguration::PK2>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const MicromorphicIsotropicMaterial& material, mfem::GridFunction& m);
    
template void CalcMicromorphicIsotropicDoubleStress<StressConfiguration::PK1>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const MicromorphicIsotropicMaterial& material, mfem::GridFunction& m);

template void CalcMicromorphicIsotropicDoubleStress<StressConfiguration::Cauchy>(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const MicromorphicIsotropicMaterial& material, mfem::GridFunction& m);

template<NonlinearFormulation form>
double GetMicromorphicIsotropicHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                const MicromorphicIsotropicMaterial& material)
{
    const int NE = u.FESpace()->GetNE(); 
    const int dim = u.FESpace()->GetMesh()->SpaceDimension();

    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double lambda, mu, eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    double ip_free_energy, total_free_energy = 0.;
    mfem::Vector N_phi;
    mfem::DenseMatrix F(dim), chi(dim), F_minus_chi(dim), E(dim), Eps(dim);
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

            lambda = material.GetMatProp("lambda")->Eval(*Tr, int_point);
            mu = material.GetMatProp("mu")->Eval(*Tr, int_point);
            eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);
            tau1 = material.GetMatProp("tau1")->Eval(*Tr, int_point);
            tau2 = material.GetMatProp("tau2")->Eval(*Tr, int_point);
            tau3 = material.GetMatProp("tau3")->Eval(*Tr, int_point);
            tau4 = material.GetMatProp("tau4")->Eval(*Tr, int_point);
            tau5 = material.GetMatProp("tau5")->Eval(*Tr, int_point);
            tau6 = material.GetMatProp("tau6")->Eval(*Tr, int_point);
            tau7 = material.GetMatProp("tau7")->Eval(*Tr, int_point);
            tau8 = material.GetMatProp("tau8")->Eval(*Tr, int_point);
            tau9 = material.GetMatProp("tau9")->Eval(*Tr, int_point);
            tau10 = material.GetMatProp("tau10")->Eval(*Tr, int_point);
            tau11 = material.GetMatProp("tau11")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }
                    F(i,j) += static_cast<double>(i==j);

                    chi(i,j) = 0.;
                    for (int k=0; k<dim; k++) {Grad_phi(i,j,k) = 0.;}
                    for (int A=0; A<dof_phi; A++)
                    {
                        chi(i,j) += N_phi(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        for (int k=0; k<dim; k++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        }
                    }
                    chi(i,j) += static_cast<double>(i==j);
                }
            }

            mfem::MultAtB(F, F, E);
            for (int i=0; i<dim; i++) {E(i,i) -= 1.;}
            E *= 0.5;

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                mfem::MultAtB(F, chi, Eps);
                for (int i=0; i<dim; i++) {Eps(i,i) -= 1.;}
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                mfem::Add(F, chi, -1., F_minus_chi);
                mfem::MultAtB(F, F_minus_chi, Eps);
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        Gamma(i,j,k) = 0.;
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

template double GetMicromorphicIsotropicHelmholtzEnergy<NonlinearFormulation::Eringen>(const mfem::GridFunction& u, 
                                                        const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material);

template double GetMicromorphicIsotropicHelmholtzEnergy<NonlinearFormulation::Physical>(const mfem::GridFunction& u, 
                                                        const mfem::GridFunction& phi, const MicromorphicIsotropicMaterial& material);

template<NonlinearFormulation form, StressConfiguration config, int dim>
void CalcMicromorphicFungUnsymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const MicromorphicFungMaterial& material, mfem::GridFunction& unsym_stress)
{
    const int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == unsym_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == unsym_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    
    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), F_minus_chi(dim), E(dim), Eps(dim);
    mfem::DenseMatrix S(dim), P(dim), sigma(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;

    unsym_stress = 0.;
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

            a = material.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = material.GetMatProp("sigma")->Eval(*Tr, int_point);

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

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    F(i,j) += static_cast<double>(i==j);

                    chi(i,j) = 0.;
                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    chi(i,j) += static_cast<double>(i==j);
                }
            }

            mfem::MultAtB(F, F, E);
            for (int i=0; i<dim; i++) {E(i,i) -= 1.;}
            E *= 0.5;

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                mfem::MultAtB(F, chi, Eps);
                for (int i=0; i<dim; i++) {Eps(i,i) -= 1.;}
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                mfem::Add(F, chi, -1., F_minus_chi);
                mfem::MultAtB(F, F_minus_chi, Eps);
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    S(i,j) = 0.;
                    S(i,j) += 2. * sigma_ * E(i,j);

                    if constexpr (form == NonlinearFormulation::Eringen)
                    {
                        S(i,j) += kappa * Eps(i,j);
                        S(i,j) += nu * Eps(j,i);
                    }
                    else if constexpr (form == NonlinearFormulation::Physical)
                    {
                        S(i,j) += nu * Eps(i,j);
                        S(i,j) += kappa * Eps(j,i);
                    }

                    if (i == j)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            S(i,j) += tau * E(k,k);
                            S(i,j) += eta * Eps(k,k);
                        }
                    }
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

            if constexpr (config == StressConfiguration::PK2)
            {
                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        unsym_stress[NE*(dim*i+j) + el] += S(i,j) * int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::PK1)
            {
                mfem::MultABt(S, F, P);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        unsym_stress[NE*(dim*i+j) + el] += P(i,j) * int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::Cauchy)
            {
                J = F.Det();
                mfem::MultABt(S, F, P);
                mfem::Mult(F, P, sigma);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        unsym_stress[NE*(dim*i+j) + el] += sigma(i,j) * int_point.weight / J;
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2, 2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK2, 2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1, 2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK1, 2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy, 2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 2>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2, 3>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK2, 3>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1, 3>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::PK1, 3>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy, 3>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template void CalcMicromorphicFungUnsymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 3>(const mfem::GridFunction& u, 
                                                const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                                mfem::GridFunction& unsym_stress);

template<NonlinearFormulation form, StressConfiguration config, int dim>
void CalcMicromorphicFungSymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const MicromorphicFungMaterial& material, mfem::GridFunction& sym_stress)
{
    const int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == sym_stress.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == sym_stress.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma_, J;
    mfem::DenseMatrix F(dim), chi(dim), F_minus_chi(dim), E(dim), Eps(dim);
    mfem::DenseMatrix Sigma(dim), Pi(dim), s(dim), dNdeta_u, dNdx_u;
    mfem::Vector N_phi;
    mfem::Array<int> u_vdofs, phi_vdofs;
    
    sym_stress = 0.;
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

            a = material.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma_ = material.GetMatProp("sigma")->Eval(*Tr, int_point);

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

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<u_dof; A++) {F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*u_dof]];}
                    F(i,j) += static_cast<double>(i==j);

                    chi(i,j) = 0.;
                    for (int B=0; B<phi_dof; B++) {chi(i,j) += N_phi(B) * phi[phi_vdofs[B+(i*dim+j)*phi_dof]];}
                    chi(i,j) += static_cast<double>(i==j);
                }
            }

            mfem::MultAtB(F, F, E);
            for (int i=0; i<dim; i++) {E(i,i) -= 1.;}
            E *= 0.5;

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                mfem::MultAtB(F, chi, Eps);
                for (int i=0; i<dim; i++) {Eps(i,i) -= 1.;}

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        Sigma(i,j) = 0.;
                        Sigma(i,j) += 4.*sigma_ * E(i,j); 
                        Sigma(i,j) += (kappa + nu - sigma_) * (Eps(i,j) + Eps(j,i));

                        if (i == j)
                        {
                            for (int k=0; k<dim; k++)
                            {
                                Sigma(i,j) += 2.*tau * E(k,k);
                                Sigma(i,j) += (2.*eta-tau) * Eps(k,k);
                            }
                        }
                    }
                }
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                mfem::Add(F, chi, -1., F_minus_chi);
                mfem::MultAtB(F, F_minus_chi, Eps);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        Sigma(i,j) = 0.;
                        Sigma(i,j) += sigma_*(Eps(i,j) + Eps(j,i));

                        if (i == j) {for (int k=0; k<dim; k++) {Sigma(i,j) += tau*Eps(k,k);}}
                    }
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

                Sigma(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1))*std::exp(Lambda);
                Sigma(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                Sigma(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1))*std::exp(Lambda);
                Sigma(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1))*std::exp(Lambda);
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

                Sigma(0,0) += a*(A1*E(0,0) + A3*E(1,1) + A5*E(0,1) + A11*E(2,2) + A14*E(0,2) + A19*E(1,2))*std::exp(Lambda);
                Sigma(0,1) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                Sigma(0,2) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                Sigma(1,0) += a*(A4*E(0,1) + A5*E(0,0) + A6*E(1,1) + A7*E(2,2) + A8*E(1,2) + A9*E(0,2))*std::exp(Lambda);
                Sigma(1,1) += a*(A2*E(1,1) + A3*E(0,0) + A6*E(0,1) + A12*E(2,2) + A15*E(0,2) + A20*E(1,2))*std::exp(Lambda);
                Sigma(1,2) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                Sigma(2,0) += a*(A9*E(0,1) + A13*E(0,2) + A14*E(0,0) + A15*E(1,1) + A16*E(2,2) + A17*E(1,2))*std::exp(Lambda);
                Sigma(2,1) += a*(A8*E(0,1) + A17*E(0,2) + A18*E(1,2) + A19*E(0,0) + A20*E(1,1) + A21*E(2,2))*std::exp(Lambda);
                Sigma(2,2) += a*(A7*E(0,1) + A10*E(2,2) + A11*E(0,0) + A12*E(1,1) + A16*E(0,2) + A12*E(2,3))*std::exp(Lambda);                
            }

            if constexpr (config == StressConfiguration::PK2)
            {
                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        sym_stress[NE*(dim*i+j) + el] += Sigma(i,j) * int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::PK1)
            {
                mfem::MultABt(Sigma, F, Pi);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        sym_stress[NE*(dim*i+j) + el] += Pi(i,j) * int_point.weight;
                    }
                }
            }
            else if constexpr (config == StressConfiguration::Cauchy)
            {
                J = F.Det();
                mfem::MultABt(Sigma, F, Pi);
                mfem::Mult(F, Pi, s);

                for (int i=0; i<dim; i++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        sym_stress[NE*(dim*i+j) + el] += s(i,j) * int_point.weight / J;
                    }
                }
            }
        }
    }
}

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2, 2>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::PK2, 2>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1, 2>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::PK1, 2>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy, 2>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 2>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK2, 3>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::PK2, 3>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::PK1, 3>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::PK1, 3>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Eringen, StressConfiguration::Cauchy, 3>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template void CalcMicromorphicFungSymStress<NonlinearFormulation::Physical, StressConfiguration::Cauchy, 3>(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, const MicromorphicFungMaterial& material, 
                                            mfem::GridFunction& sym_stress);

template<NonlinearFormulation form, int dim>
double GetMicromorphicFungHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                            const MicromorphicFungMaterial& material)
{
    const int NE = u.FESpace()->GetNE();

    MFEM_VERIFY(dim == u.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(NE == phi.FESpace()->GetNE(), "GridFunctions must use the same mesh.");
    MFEM_VERIFY(dim == phi.FESpace()->GetMesh()->SpaceDimension(), "GridFunctions must use the same mesh.");

    double a, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11;
    double A12, A13, A14, A15, A16, A17, A18, A19, A20, A21, Lambda;
    double eta, nu, kappa, tau, sigma;
    double tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    double ip_free_energy, total_free_energy = 0.;

    mfem::Vector N_phi;
    mfem::DenseMatrix F(dim), chi(dim), F_minus_chi(dim), E(dim), Eps(dim);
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

            a = material.GetMatProp("a")->Eval(*Tr, int_point);
            A1 = material.GetMatProp("A1")->Eval(*Tr, int_point);
            A2 = material.GetMatProp("A2")->Eval(*Tr, int_point);
            A3 = material.GetMatProp("A3")->Eval(*Tr, int_point);
            A4 = material.GetMatProp("A4")->Eval(*Tr, int_point);
            A5 = material.GetMatProp("A5")->Eval(*Tr, int_point);
            A6 = material.GetMatProp("A6")->Eval(*Tr, int_point);
            eta = material.GetMatProp("eta")->Eval(*Tr, int_point);
            nu = material.GetMatProp("nu")->Eval(*Tr, int_point);
            kappa = material.GetMatProp("kappa")->Eval(*Tr, int_point);
            tau = material.GetMatProp("tau")->Eval(*Tr, int_point);
            sigma = material.GetMatProp("sigma")->Eval(*Tr, int_point);
            tau1 = material.GetMatProp("tau1")->Eval(*Tr, int_point);
            tau2 = material.GetMatProp("tau2")->Eval(*Tr, int_point);
            tau3 = material.GetMatProp("tau3")->Eval(*Tr, int_point);
            tau4 = material.GetMatProp("tau4")->Eval(*Tr, int_point);
            tau5 = material.GetMatProp("tau5")->Eval(*Tr, int_point);
            tau6 = material.GetMatProp("tau6")->Eval(*Tr, int_point);
            tau7 = material.GetMatProp("tau7")->Eval(*Tr, int_point);
            tau8 = material.GetMatProp("tau8")->Eval(*Tr, int_point);
            tau9 = material.GetMatProp("tau9")->Eval(*Tr, int_point);
            tau10 = material.GetMatProp("tau10")->Eval(*Tr, int_point);
            tau11 = material.GetMatProp("tau11")->Eval(*Tr, int_point);

            for(int i=0; i<dim; i++)
            {
                for(int j=0; j<dim; j++)
                {
                    F(i,j) = 0.;
                    for (int A=0; A<dof_u; A++)
                    {
                        F(i,j) += dNdx_u(A,j) * u[u_vdofs[A+i*dof_u]];
                    }
                    F(i,j) += static_cast<double>(i==j);

                    chi(i,j) = 0.;
                    for (int k=0; k<dim; k++) {Grad_phi(i,j,k) = 0.;}
                    for (int A=0; A<dof_phi; A++)
                    {
                        chi(i,j) += N_phi(A) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        for (int k=0; k<dim; k++)
                        {
                            Grad_phi(i,j,k) += dNdx_phi(A,k) * phi[phi_vdofs[A+(dim*i+j)*dof_phi]];
                        }
                    }
                    chi(i,j) += static_cast<double>(i==j);
                }
            }

            mfem::MultAtB(F, F, E);
            for (int i=0; i<dim; i++) {E(i,i) -= 1.;}
            E *= 0.5;

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                mfem::MultAtB(F, chi, Eps);
                for (int i=0; i<dim; i++) {Eps(i,i) -= 1.;}
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                mfem::Add(F, chi, -1., F_minus_chi);
                mfem::MultAtB(F, F_minus_chi, Eps);
            }

            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        Gamma(i,j,k) = 0.;
                        for (int p=0; p<dim; p++)
                        {
                            Gamma(i,j,k) += F(p,i) * Grad_phi(p,j,k);
                        }
                    }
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

template double GetMicromorphicFungHelmholtzEnergy<NonlinearFormulation::Eringen, 2>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicFungMaterial& material);

template double GetMicromorphicFungHelmholtzEnergy<NonlinearFormulation::Physical, 2>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicFungMaterial& material);

template double GetMicromorphicFungHelmholtzEnergy<NonlinearFormulation::Eringen, 3>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicFungMaterial& material);

template double GetMicromorphicFungHelmholtzEnergy<NonlinearFormulation::Physical, 3>(const mfem::GridFunction& u, 
                                                    const mfem::GridFunction& phi, const MicromorphicFungMaterial& material);

void CalcForbeniusNorm(const mfem::GridFunction& tensor, mfem::GridFunction& forb_norm)
{
    const int dim = tensor.FESpace()->GetMesh()->SpaceDimension();
    const int num_vertices = tensor.Size()/(dim*dim);

    MFEM_VERIFY(num_vertices == forb_norm.Size(), 
                "tensor and forb_norm must use same order elements on the same mesh");

    double sum_squares;
    for (int i=0; i<num_vertices; i++)
    {
        sum_squares = 0.;
        for (int j=0; j<(dim*dim); j++)
        {
            sum_squares += std::pow(tensor[i+j*num_vertices], 2);
        }
        forb_norm[i] = std::sqrt(sum_squares);
    }
}
