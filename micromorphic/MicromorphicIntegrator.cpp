#include "MicromorphicIntegrator.hpp"

MicromorphicIntegrator::MicromorphicIntegrator(MicromorphicMaterial& material, Block block)
{
    form_ = material.GetMaterialDescription();
    material_ = &material;
    block_ = block;
}

void AssembleMindlinTopLeftElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::DenseMatrix& elmat, MicromorphicMaterial* material, 
                                            mfem::DenseMatrix& dNdeta, mfem::DenseMatrix& dNdx)
{
    double lambda, mu, b1, b2, b3, g1, g2;
    int dof = el.GetDof();
    int dim = el.GetDim();
    dNdeta.SetSize(dof, dim);
    dNdx.SetSize(dof, dim);
    elmat.SetSize(dim*dof);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        
        lambda = material->Get_lambda()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        mu = material->Get_mu()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b1 = material->Get_b1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2 = material->Get_b2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3 = material->Get_b3()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g1 = material->Get_g1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g2 = material->Get_g2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                for (int m=0; m<dim; m++)
                {
                    for (int A=0; A<dof; A++)
                    {
                        for (int j=0; j<dim; j++)
                        {
                            elmat((dof*i+B),(dof*m+A)) += dNdx(B,j)*dNdx(A,j)*(i==m)*(mu+b2+2.*g2);
                            elmat((dof*i+B),(dof*m+A)) += dNdx(B,j)*dNdx(A,i)*(j==m)*(mu+b3+2.*g2);
                            elmat((dof*i+B),(dof*m+A)) += dNdx(B,j)*dNdx(A,m)*(i==j)*(lambda+b1+2.*g1);
                        }
                    }
                }
            }
        }
    }
}

void AssembleEringenTopLeftElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::DenseMatrix& elmat, MicromorphicMaterial* material, 
                                            mfem::DenseMatrix& dNdeta, mfem::DenseMatrix& dNdx)
{
    double lambda, mu, eta, nu, kappa, tau, sigma;
    int dof = el.GetDof();
    int dim = el.GetDim();
    dNdeta.SetSize(dof, dim);
    dNdx.SetSize(dof, dim);
    elmat.SetSize(dim*dof);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        
        lambda = material->Get_lambda()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        mu = material->Get_mu()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        eta = material->Get_eta()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu = material->Get_nu()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa = material->Get_kappa()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau = material->Get_tau()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        sigma = material->Get_sigma()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                for (int m=0; m<dim; m++)
                {
                    for (int A=0; A<dof; A++)
                    {
                        for (int j=0; j<dim; j++)
                        {
                            elmat((dof*i+B),(dof*m+A)) += dNdx(B,j)*dNdx(A,j)*(i==m)*(mu+sigma+kappa);
                            elmat((dof*i+B),(dof*m+A)) += dNdx(B,j)*dNdx(A,i)*(j==m)*(mu+sigma+nu);
                            elmat((dof*i+B),(dof*m+A)) += dNdx(B,j)*dNdx(A,m)*(i==j)*(lambda+tau+eta);
                        }
                    }
                }
            }
        }
    }
}

void AssembleMindlinBottomRightElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elmat, MicromorphicMaterial* material, 
                                                mfem::DenseMatrix& dNdeta, mfem::DenseMatrix& dNdx, mfem::Vector& N)
{
    double b1, b2, b3, A1, A2, A3, A4, A5, A8, A10, A11, A13, A14, A15;
    int dof = el.GetDof();
    int dim = el.GetDim();
    dNdeta.SetSize(dof, dim);
    dNdx.SetSize(dof, dim);
    N.SetSize(dof);
    elmat.SetSize(dim*dim*dof);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        el.CalcShape(int_point, N);

        b1 = material->Get_b1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2 = material->Get_b2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3 = material->Get_b3()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A1 = material->Get_A1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A2 = material->Get_A2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A3 = material->Get_A3()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A4 = material->Get_A4()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A5 = material->Get_A5()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A8 = material->Get_A8()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A10 = material->Get_A10()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A11 = material->Get_A11()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A13 = material->Get_A13()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A14 = material->Get_A14()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A15 = material->Get_A15()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
    
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof; B++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            for (int A=0; A<dof; A++)
                            {
                                for (int k=0; k<dim; k++)
                                {
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,n)*(k==m)*(i==j)*A1;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,i)*(m==n)*(j==k)*A1;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,j)*(m==n)*(i==k)*A2;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,m)*(k==n)*(i==j)*A2;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,k)*(m==n)*(i==j)*A3;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,n)*(i==m)*(j==k)*A4;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,m)*(i==n)*(j==k)*A5;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,n)*(j==m)*(i==k)*A5;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,m)*(j==n)*(i==k)*A8;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,k)*(i==m)*(j==n)*A10;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,i)*(j==m)*(k==n)*A11;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,j)*(k==m)*(i==n)*A11;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,j)*(i==m)*(k==n)*A13;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,k)*(j==m)*(i==n)*A14;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,i)*(k==m)*(j==n)*A15;
                                }
                                elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N(B)*N(A)*(i==m)*(j==n)*b2;
                                elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N(B)*N(A)*(j==m)*(i==n)*b3;
                                elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N(B)*N(A)*(m==n)*(i==j)*b1;
                            }
                        }
                    }
                }
            }
        }
    }
}

void AssembleEringenBottomRightElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elmat, MicromorphicMaterial* material, 
                                                mfem::DenseMatrix& dNdeta, mfem::DenseMatrix& dNdx, mfem::Vector& N)
{
    double eta, nu, kappa, tau, sigma, tau1, tau2, tau3;
    double tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    int dof = el.GetDof();
    int dim = el.GetDim();
    dNdeta.SetSize(dof, dim);
    dNdx.SetSize(dof, dim);
    N.SetSize(dof);
    elmat.SetSize(dim*dim*dof);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        el.CalcShape(int_point, N);

        eta = material->Get_eta()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu = material->Get_nu()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa = material->Get_kappa()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau = material->Get_tau()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        sigma = material->Get_sigma()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau1 = material->Get_tau1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau2 = material->Get_tau2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau3 = material->Get_tau3()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau4 = material->Get_tau4()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau5 = material->Get_tau5()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau6 = material->Get_tau6()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau7 = material->Get_tau7()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau8 = material->Get_tau8()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau9 = material->Get_tau9()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau10 = material->Get_tau10()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau11 = material->Get_tau11()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
    
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof; B++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            for (int A=0; A<dof; A++)
                            {
                                for (int k=0; k<dim; k++)
                                {
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,m)*(i==n)*(j==k)*tau1;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,n)*(j==m)*(i==k)*tau1;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,i)*(m==n)*(j==k)*tau2;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,n)*(k==m)*(i==j)*tau2;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,n)*(i==m)*(j==k)*tau3;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,m)*(j==n)*(i==k)*tau4;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,j)*(m==n)*(i==k)*tau5;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,m)*(k==n)*(i==j)*tau5;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,k)*(m==n)*(i==j)*tau6;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,k)*(i==m)*(j==n)*tau7;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,i)*(j==m)*(k==n)*tau8;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,j)*(k==m)*(i==n)*tau8;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,i)*(k==m)*(j==n)*tau9;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,j)*(i==m)*(k==n)*tau10;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx(B,k)*dNdx(A,k)*(j==m)*(i==n)*tau11;
                                }
                                elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N(B)*N(A)*(i==m)*(j==n)*(kappa-sigma);
                                elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N(B)*N(A)*(j==m)*(i==n)*(nu-sigma);
                                elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N(B)*N(A)*(m==n)*(i==j)*(eta-tau);
                            }
                        }
                    }
                }
            }
        }
    }
}

void MicromorphicIntegrator::AssembleElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat)
{
    if (block_ == Block::TopLeft)
    {
        if (form_ == Formulation::Mindlin) 
        { 
            AssembleMindlinTopLeftElementMatrix(el, Tr, elmat, material_, dNdeta_, dNdx_);
        }
        else if (form_ == Formulation::Eringen)
        {
            AssembleEringenTopLeftElementMatrix(el, Tr, elmat, material_, dNdeta_, dNdx_);
        }
        else {MFEM_ABORT("Unrecognized formulation type in BilinearForm assembly.");}
    }
    else if (block_ == Block::BottomRight)
    {
        if (form_ == Formulation::Mindlin)
        {
            AssembleMindlinBottomRightElementMatrix(el, Tr, elmat, material_, dNdeta_, dNdx_, N_);
        }
        else if (form_ == Formulation::Eringen)
        {
            AssembleEringenBottomRightElementMatrix(el, Tr, elmat, material_, dNdeta_, dNdx_, N_);
        }
        else {MFEM_ABORT("Unrecognized formulation type in BilinearForm assembly.");}        
    }
    else {MFEM_ABORT("Expected Block::TopLeft or Block::BottomRight for BilinearForm assembly.");}
}

void AssembleMindlinTopRightElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                            mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat, 
                                            MicromorphicMaterial* material, mfem::DenseMatrix& dNdeta, 
                                            mfem::DenseMatrix& dNdx, mfem::Vector& N)
{
    double b1, b2, b3, g1, g2;
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();
    dNdeta.SetSize(test_dof, dim);
    dNdx.SetSize(test_dof, dim);
    N.SetSize(trial_dof);
    elmat.SetSize(test_dof*dim, trial_dof*dim*dim);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        b1 = material->Get_b1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2 = material->Get_b2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3 = material->Get_b3()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g1 = material->Get_g1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g2 = material->Get_g2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        trial_fe.CalcShape(int_point, N);

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<test_dof; B++)
            {
                for (int m=0; m<dim; m++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            for (int j=0; j<dim; j++)
                            {
                                elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) -= dNdx(B,j)*N(A)*(i==m)*(j==n)*(b2+g2);
                                elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) -= dNdx(B,j)*N(A)*(j==m)*(i==n)*(b3+g2);
                                elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) -= dNdx(B,j)*N(A)*(m==n)*(i==j)*(b1+g1);
                            }
                        }
                    }
                }
            }
        }
    }
}

void AssembleEringenTopRightElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                            mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat, 
                                            MicromorphicMaterial* material, mfem::DenseMatrix& dNdeta, 
                                            mfem::DenseMatrix& dNdx, mfem::Vector& N)
{
    double eta, nu, kappa;
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();
    dNdeta.SetSize(test_dof, dim);
    dNdx.SetSize(test_dof, dim);
    N.SetSize(trial_dof);
    elmat.SetSize(test_dof*dim, trial_dof*dim*dim);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        eta = material->Get_eta()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu = material->Get_nu()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa = material->Get_kappa()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        trial_fe.CalcShape(int_point, N);

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<test_dof; B++)
            {
                for (int m=0; m<dim; m++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            for (int j=0; j<dim; j++)
                            {
                                elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) += dNdx(B,j)*N(A)*(i==m)*(j==n)*nu;
                                elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) += dNdx(B,j)*N(A)*(j==m)*(i==n)*kappa;
                                elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) += dNdx(B,j)*N(A)*(m==n)*(i==j)*eta;
                            }
                        }
                    }
                }
            }
        }
    }
}

void AssembleMindlinBottomLeftElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                            mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat,
                                            MicromorphicMaterial* material, mfem::DenseMatrix& dNdeta, 
                                            mfem::DenseMatrix& dNdx, mfem::Vector& N)
{
    double b1, b2, b3, g1, g2;
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();
    dNdeta.SetSize(trial_dof, dim);
    dNdx.SetSize(trial_dof, dim);
    N.SetSize(test_dof);
    elmat.SetSize(test_dof*dim*dim, trial_dof*dim);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        b1 = material->Get_b1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2 = material->Get_b2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3 = material->Get_b3()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g1 = material->Get_g1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g2 = material->Get_g2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcShape(int_point, N);
        trial_fe.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<test_dof; B++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) -= N(B)*dNdx(A,j)*(i==m)*(b2+g2);
                            elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) -= N(B)*dNdx(A,i)*(j==m)*(b3+g2);
                            elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) -= N(B)*dNdx(A,m)*(i==j)*(b1+g1);
                        }
                    }
                }
            }
        }
    }
}

void AssembleEringenBottomLeftElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                            mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat,
                                            MicromorphicMaterial* material, mfem::DenseMatrix& dNdeta, 
                                            mfem::DenseMatrix& dNdx, mfem::Vector& N)
{
    double eta, nu, kappa;
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();
    dNdeta.SetSize(trial_dof, dim);
    dNdx.SetSize(trial_dof, dim);
    N.SetSize(test_dof);
    elmat.SetSize(test_dof*dim*dim, trial_dof*dim);
    elmat = 0.;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        eta = material->Get_eta()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu = material->Get_nu()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa = material->Get_kappa()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcShape(int_point, N);
        trial_fe.CalcDShape(int_point, dNdeta);
        mfem::Mult(dNdeta, Tr.InverseJacobian(), dNdx);
        
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<test_dof; B++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) += N(B)*dNdx(A,j)*(i==m)*nu;
                            elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) += N(B)*dNdx(A,i)*(j==m)*kappa;
                            elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) += N(B)*dNdx(A,m)*(i==j)*eta;
                        }
                    }
                }
            }
        }
    }
}

void MicromorphicIntegrator::AssembleElementMatrix2(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                                    mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    if(block_ == Block::TopRight)
    {
        if (form_ == Formulation::Mindlin)
        {
            AssembleMindlinTopRightElementMatrix(trial_fe, test_fe, Tr, elmat, material_, dNdeta_, dNdx_, N_);
        }
        else if (form_ == Formulation::Eringen)
        {
            AssembleEringenTopRightElementMatrix(trial_fe, test_fe, Tr, elmat, material_, dNdeta_, dNdx_, N_);
        }
        else {MFEM_ABORT("Unrecognized formulation type in MixedBilinearForm assembly.");}
    }
    else if (block_ == Block::BottomLeft)
    {
        if (form_ == Formulation::Mindlin)
        {
            AssembleMindlinBottomLeftElementMatrix(trial_fe, test_fe, Tr, elmat, material_, dNdeta_, dNdx_, N_);
        }
        else if (form_ == Formulation::Eringen)
        {
            AssembleEringenBottomLeftElementMatrix(trial_fe, test_fe, Tr, elmat, material_, dNdeta_, dNdx_, N_);
        }
        else {MFEM_ABORT("Unrecognized formulation type in MixedBilinearForm assembly.");}
    }
    else{MFEM_ABORT("Expected Block::TopRight or Block::BottomLeft for MixedBilinearForm assembly.");}
}

void ComputeFiniteDeformationBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                            mfem::ElementTransformation& Tr, 
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            MicromorphicMaterial* MicroMat,
                                            mfem::Vector& elresvec)
{
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix phi, Gradu, F, S, dNdeta_u, dNdx_u, tmp1, tmp2;
    mfem::Vector N_phi;

    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    phi.SetSize(dim,dim);
    dNdeta_u.SetSize(dof_u,dim);
    dNdx_u.SetSize(dof_u,dim);
    N_phi.SetSize(dof_phi);    
    Gradu.SetSize(dim,dim);
    F.SetSize(dim,dim);
    S.SetSize(dim,dim);
    elresvec.SetSize(dof_u*dim);
    tmp1.SetSize(dim,dim);
    tmp2.SetSize(dim,dim);

    int order = (el[0]->GetOrder() >= el[1]->GetOrder()) ? el[0]->GetOrder() : el[1]->GetOrder();
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elresvec = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u);
        mfem::Mult(dNdeta_u, Tr.InverseJacobian(), dNdx_u);
        el[1]->CalcShape(int_point, N_phi);

        lambda = MicroMat->Get_lambda()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        mu = MicroMat->Get_mu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        eta = MicroMat->Get_eta()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu = MicroMat->Get_nu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa = MicroMat->Get_kappa()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau = MicroMat->Get_tau()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma = MicroMat->Get_sigma()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute phi, displacment gradient, and deformation gradient
        Gradu = 0.;
        phi = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu(i,j) += dNdx_u(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F(i,j) = Gradu(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
            }
        }

        // Compute stress measure S
        S = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S(k,m) += (mu+sigma)*(Gradu(k,m)+Gradu(m,k));
                S(k,m) += kappa*(phi(k,m)+Gradu(m,k));
                S(k,m) += nu*(phi(m,k)+Gradu(k,m));

                for (int p=0; p<dim; p++)
                {
                    S(k,m) += (lambda+tau)*Gradu(p,p)*(k==m);
                    S(k,m) += (mu+sigma)*Gradu(p,k)*Gradu(p,m);
                    S(k,m) += kappa*Gradu(p,k)*phi(p,m);
                    S(k,m) += nu*Gradu(p,m)*phi(p,k);
                    S(k,m) += eta*(phi(p,p)+Gradu(p,p))*(k==m);

                    for (int r=0; r<dim; r++)
                    {
                        S(k,m) += (lambda+tau)*(Gradu(r,p)*Gradu(r,p)/2.)*(k==m);
                        S(k,m) += eta*phi(r,p)*Gradu(r,p)*(k==m);
                    }
                }
            }
        }

        // Transform S
        mfem::Mult(F,S,tmp1);
        mfem::MultABt(tmp1,F,tmp2);

        // Compute the residual vector
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                for (int j=0; j<dim; j++)
                {
                    elresvec[i*dof_u+B] += dNdx_u(B,j)*tmp2(j,i); // Transposed
                }
            }
        }
    }
}

void ComputeFiniteDeformationBAMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                            mfem::ElementTransformation& Tr, 
                                            const mfem::Array<const mfem::Vector*>& elfun, 
                                            MicromorphicMaterial* MicroMat,
                                            mfem::Vector& elresvec)
{
    double eta, nu, kappa, tau, sigma, tau1, tau2, tau3;
    double tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    mfem::Vector N_phi;
    mfem::DenseMatrix phi, Gradu, F, chi, SS, tmp3, tmp4;
    mfem::DenseMatrix dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseTensor Gradphi, M, tmp1, tmp2;

    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    phi.SetSize(dim,dim);
    Gradphi.SetSize(dim, dim, dim);
    Gradu.SetSize(dim,dim);
    dNdeta_u.SetSize(dof_u,dim);
    dNdx_u.SetSize(dof_u,dim);
    dNdeta_phi.SetSize(dof_phi,dim);
    dNdx_phi.SetSize(dof_phi,dim);
    N_phi.SetSize(dof_phi);
    F.SetSize(dim,dim);
    chi.SetSize(dim,dim);
    SS.SetSize(dim,dim);
    M.SetSize(dim,dim,dim);
    tmp1.SetSize(dim,dim,dim);
    tmp2.SetSize(dim,dim,dim);
    tmp3.SetSize(dim,dim);
    tmp4.SetSize(dim,dim);
    elresvec.SetSize(dof_phi*dim*dim);

    int order = (el[0]->GetOrder() >= el[1]->GetOrder()) ? el[0]->GetOrder() : el[1]->GetOrder();
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elresvec = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u);
        mfem::Mult(dNdeta_u, Tr.InverseJacobian(), dNdx_u);
        el[1]->CalcDShape(int_point, dNdeta_phi);
        mfem::Mult(dNdeta_phi, Tr.InverseJacobian(), dNdx_phi);
        el[1]->CalcShape(int_point, N_phi);

        eta = MicroMat->Get_eta()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu = MicroMat->Get_nu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa = MicroMat->Get_kappa()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau = MicroMat->Get_tau()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma = MicroMat->Get_sigma()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau1 = MicroMat->Get_tau1()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau2 = MicroMat->Get_tau2()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau3 = MicroMat->Get_tau3()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau4 = MicroMat->Get_tau4()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau5 = MicroMat->Get_tau5()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau6 = MicroMat->Get_tau6()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau7 = MicroMat->Get_tau7()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau8 = MicroMat->Get_tau8()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau9 = MicroMat->Get_tau9()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau10 = MicroMat->Get_tau10()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau11 = MicroMat->Get_tau11()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute the gradients and deformation tensors
        Gradu = 0.;
        phi = 0.;
        Gradphi = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu(i,j) += dNdx_u(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F(i,j) = Gradu(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi(i,j,k) += dNdx_phi(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi(i,j) = phi(i,j) + static_cast<double>(i==j);
            }
        }
                
        // Compute M
        M = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        M(m,n,p) += tau1*(Gradphi(q,m,q)*(n==p)+Gradphi(n,q,q)*(m==p));
                        M(m,n,p) += tau2*(Gradphi(q,q,m)*(n==p)+Gradphi(p,q,q)*(m==n));
                        M(m,n,p) += tau3*Gradphi(m,q,q)*(n==p);
                        M(m,n,p) += tau4*Gradphi(q,n,q)*(m==p);
                        M(m,n,p) += tau5*(Gradphi(q,q,n)*(m==p)+Gradphi(q,p,q)*(m==n));
                        M(m,n,p) += tau6*Gradphi(q,q,p)*(m==n);
                        M(m,n,p) += tau7*Gradu(q,m)*Gradphi(q,n,p);
                        M(m,n,p) += tau8*(Gradu(q,n)*Gradphi(q,p,m)+Gradu(q,p)*Gradphi(q,m,n));
                        M(m,n,p) += tau9*Gradu(q,p)*Gradphi(q,n,m);
                        M(m,n,p) += tau10*Gradu(q,m)*Gradphi(q,p,n);
                        M(m,n,p) += tau11*Gradu(q,n)*Gradphi(q,m,p);
                        
                        for (int r=0; r<dim; r++)
                        {
                            M(m,n,p) += tau1*(Gradu(r,q)*Gradphi(r,m,q)*(n==p)+Gradu(r,n)*Gradphi(r,q,q)*(m==p));
                            M(m,n,p) += tau2*(Gradu(r,q)*Gradphi(r,q,m)*(n==p)+Gradu(r,p)*Gradphi(r,q,q)*(m==n));
                            M(m,n,p) += tau3*Gradu(r,m)*Gradphi(r,q,q)*(n==p);
                            M(m,n,p) += tau4*Gradu(r,q)*Gradphi(r,n,q)*(m==p);
                            M(m,n,p) += tau5*(Gradu(r,q)*Gradphi(r,q,n)*(m==p)+Gradu(r,q)*Gradphi(r,p,q)*(m==n));
                            M(m,n,p) += tau6*Gradu(r,q)*Gradphi(r,q,p)*(m==n);
                        }
                    }
                    M(m,n,p) += tau7*Gradphi(m,n,p);
                    M(m,n,p) += tau8*(Gradphi(n,p,m)+Gradphi(p,m,n));
                    M(m,n,p) += tau9*Gradphi(p,n,m);
                    M(m,n,p) += tau10*Gradphi(m,p,n);
                    M(m,n,p) += tau11*Gradphi(n,m,p);
                }
            }   
        }

        // Compute SIGMA - S = SS
        SS = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                SS(q,m) += sigma*(Gradu(q,m)+Gradu(m,q));
                SS(q,m) += (kappa-sigma)*(phi(q,m)+Gradu(m,q));
                SS(q,m) += (nu-sigma)*(phi(m,q)+Gradu(q,m));

                for (int p=0; p<dim; p++)
                {
                    SS(q,m) += tau*Gradu(p,p)*(q==m);
                    SS(q,m) += sigma*Gradu(p,q)*Gradu(p,m);
                    SS(q,m) += (eta-tau)*(phi(p,p)+Gradu(p,p))*(q==m);
                    SS(q,m) += (kappa-sigma)*Gradu(p,q)*phi(p,m);
                    SS(q,m) += (nu-sigma)*Gradu(p,m)*phi(p,q);

                    for (int r=0; r<dim; r++)
                    {
                        SS(q,m) += tau*(Gradu(r,p)*Gradu(r,p)/2.)*(q==m);
                        SS(q,m) += (eta-tau)*phi(r,p)*Gradu(r,p)*(q==m);
                    }
                }
            }
        }

        // Tensor multiplications to transform M
        tmp1 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp1(i,n,p) += F(i,m)*M(m,n,p);
                    }
                }
            }
        }
        tmp2 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        tmp2(i,j,p) += F(j,n)*tmp1(i,n,p);
                    }
                }
            }
        }
        tmp1 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int k=0; k<dim; k++)
                {
                    for (int p=0; p<dim; p++)
                    {
                        tmp1(i,j,k) += tmp2(i,j,p)*chi(k,p);
                    }
                }
            }
        }

        // Transform SS
        mfem::Mult(F,SS,tmp3);
        mfem::MultABt(tmp3,F,tmp4);

        // Compute the residual vector
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        elresvec[(dim*i+j)*dof_phi+B] += dNdx_phi(B,k)*tmp1(i,j,k);
                    }
                    elresvec[(dim*i+j)*dof_phi+B] += N_phi(B)*tmp4(j,i);
                }
            }
        }
    }
}

void ComputeFiniteDeformationBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            MicromorphicMaterial* MicroMat,
                                            mfem::DenseMatrix& elgradmat)
{
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix phi, Gradu, F, S, dNdeta_u, dNdx_u, tmp1, tmp2, tmp3, tmp4, dSdu;
    mfem::Vector N_phi;
    
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    phi.SetSize(dim,dim);
    dNdeta_u.SetSize(dof_u,dim);
    dNdx_u.SetSize(dof_u,dim);
    N_phi.SetSize(dof_phi);    
    Gradu.SetSize(dim,dim);
    F.SetSize(dim,dim);
    S.SetSize(dim,dim);
    dSdu.SetSize(dim*dim,dof_u*dim);
    tmp1.SetSize(dim,dim);
    tmp2.SetSize(dim,dim);
    tmp3.SetSize(dim*dim,dof_u*dim);
    tmp4.SetSize(dim*dim,dof_u*dim);
    elgradmat.SetSize(dof_u*dim, dof_u*dim);

    int order = (el[0]->GetOrder() >= el[1]->GetOrder()) ? el[0]->GetOrder() : el[1]->GetOrder();
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u);
        mfem::Mult(dNdeta_u, Tr.InverseJacobian(), dNdx_u);
        el[1]->CalcShape(int_point, N_phi);

        lambda = MicroMat->Get_lambda()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        mu = MicroMat->Get_mu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        eta = MicroMat->Get_eta()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu = MicroMat->Get_nu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa = MicroMat->Get_kappa()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau = MicroMat->Get_tau()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma = MicroMat->Get_sigma()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute phi, displacment gradient, and deformation gradient
        Gradu = 0.;
        phi = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu(i,j) += dNdx_u(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F(i,j) = Gradu(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
            }
        }

        // Compute stress measure S and its derivatives dSdu
        S = 0.;
        dSdu = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S(k,m) += (mu+sigma)*(Gradu(k,m)+Gradu(m,k));
                S(k,m) += kappa*(phi(k,m)+Gradu(m,k));
                S(k,m) += nu*(phi(m,k)+Gradu(k,m));

                for (int p=0; p<dim; p++)
                {
                    S(k,m) += (lambda+tau)*Gradu(p,p)*(k==m);
                    S(k,m) += (mu+sigma)*Gradu(p,k)*Gradu(p,m);
                    S(k,m) += kappa*Gradu(p,k)*phi(p,m);
                    S(k,m) += nu*Gradu(p,m)*phi(p,k);
                    S(k,m) += eta*(phi(p,p)+Gradu(p,p))*(k==m);

                    for (int r=0; r<dim; r++)
                    {
                        S(k,m) += (lambda+tau)*(Gradu(r,p)*Gradu(r,p)/2.)*(k==m);
                        S(k,m) += eta*phi(r,p)*Gradu(r,p)*(k==m);
                    }
                }

                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        dSdu((k*dim+m),(v*dof_u+H)) += (lambda+tau)*dNdx_u(H,v)*(k==m);
                        dSdu((k*dim+m),(v*dof_u+H)) += (mu+sigma)*(dNdx_u(H,m)*(k==v)+dNdx_u(H,k)*(m==v));
                        dSdu((k*dim+m),(v*dof_u+H)) += (mu+sigma)*(dNdx_u(H,k)*Gradu(v,m)+dNdx_u(H,m)*Gradu(v,k));
                        dSdu((k*dim+m),(v*dof_u+H)) += eta*dNdx_u(H,v)*(k==m);
                        dSdu((k*dim+m),(v*dof_u+H)) += kappa*(dNdx_u(H,k)*(m==v)+dNdx_u(H,k)*phi(v,m));
                        dSdu((k*dim+m),(v*dof_u+H)) += nu*(dNdx_u(H,m)*(k==v)+dNdx_u(H,m)*phi(v,k));

                        for (int p=0; p<dim; p++)
                        {
                            dSdu((k*dim+m),(v*dof_u+H)) += (lambda+tau)*(dNdx_u(H,p)*Gradu(v,p))*(k==m);
                            dSdu((k*dim+m),(v*dof_u+H)) += eta*dNdx_u(H,p)*phi(v,p)*(k==m);
                        }
                    }
                }
            }
        }

        // Part A of the formulation
        mfem::MultABt(S,F,tmp1);

        // Part B of the formulation
        tmp3 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        tmp3((j*dim+m),vH) += F(j,k)*dSdu((k*dim+m),vH);
                    }
                }
            }
        }
        tmp4 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp4((j*dim+i),vH) += tmp3((j*dim+m),vH)*F(i,m);
                    }
                }
            }
        }
        
        // Part C of the formulation
        mfem::Mult(F,S,tmp2);

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        for (int k=0; k<dim; k++)
                        {
                            elgradmat((i*dof_u+B),(v*dof_u+H)) += dNdx_u(B,v)*dNdx_u(H,k)*tmp1(k,i);
                            elgradmat((i*dof_u+B),(v*dof_u+H)) += dNdx_u(B,k)*tmp4((k*dim+i),(v*dof_u+H));
                        
                            for (int m=0; m<dim; m++)
                            {
                                elgradmat((i*dof_u+B),(v*dof_u+H)) += dNdx_u(B,k)*tmp2(k,m)*dNdx_u(H,m)*(i==v);
                            }
                        }
                    }
                }
            }
        }
    }
}

void ComputeFiniteDeformationBLMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            MicromorphicMaterial* MicroMat,
                                            mfem::DenseMatrix& elgradmat)
{
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix Gradu, F, dNdeta_u, dNdx_u, tmp1, tmp2, dSdphi;
    mfem::Vector N_phi;

    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u.SetSize(dof_u,dim);
    dNdx_u.SetSize(dof_u,dim);
    N_phi.SetSize(dof_phi);    
    Gradu.SetSize(dim,dim);
    F.SetSize(dim,dim);
    tmp1.SetSize(dim*dim,dof_phi*dim*dim);
    tmp2.SetSize(dim*dim,dof_phi*dim*dim);
    dSdphi.SetSize(dim*dim,dof_phi*dim*dim);
    elgradmat.SetSize(dof_u*dim,dof_phi*dim*dim);
    
    int order = (el[0]->GetOrder() >= el[1]->GetOrder()) ? el[0]->GetOrder() : el[1]->GetOrder();
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u);
        mfem::Mult(dNdeta_u, Tr.InverseJacobian(), dNdx_u);
        el[1]->CalcShape(int_point, N_phi);

        eta = MicroMat->Get_eta()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu = MicroMat->Get_nu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa = MicroMat->Get_kappa()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute phi, displacment gradient, and deformation gradient
        Gradu = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu(i,j) += dNdx_u(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F(i,j) = Gradu(i,j) + static_cast<double>(i==j);
            }
        }

        dSdphi = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int v=0; v<dim; v++)
                {
                    for (int w=0; w<dim; w++)
                    {
                        for (int H=0; H<dof_phi; H++)
                        {
                            dSdphi((k*dim+m),((v*dim+w)*dof_phi+H)) += eta*N_phi[H]*((v==w)+Gradu(v,w))*(k==m);
                            dSdphi((k*dim+m),((v*dim+w)*dof_phi+H)) += kappa*N_phi[H]*((k==v)+Gradu(v,k))*(m==w);
                            dSdphi((k*dim+m),((v*dim+w)*dof_phi+H)) += nu*N_phi[H]*((m==v)+Gradu(v,m))*(k==w);
                        }
                    }
                }
            }
        }
        
        // Transform to undeformed configuration
        tmp1 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int k=0; k<dim; k++)
                    {
                        tmp1((j*dim+m),vwH) += F(j,k)*dSdphi((k*dim+m),vwH);
                    }
                }
            }
        }
        tmp2 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp2((j*dim+i),vwH) += tmp1((j*dim+m),vwH)*F(i,m);
                    }
                }
            }   
        }

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        elgradmat((i*dof_u+B),vwH) += dNdx_u(B,j)*tmp2((j*dim+i),vwH);
                    }
                }
            }
        }
    }
}

void ComputeFiniteDeformationBAMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            MicromorphicMaterial* MicroMat,
                                            mfem::DenseMatrix& elgradmat)
{
    double eta, nu, kappa, tau, sigma, tau1, tau2, tau3;
    double tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    mfem::Vector N_phi;
    mfem::DenseMatrix phi, Gradu, F, chi, SS, dMdu, dSSdu;
    mfem::DenseMatrix dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseMatrix tmp4, tmp5, tmp6, tmp7, tmp8, tmp9;
    mfem::DenseTensor Gradphi, M, tmp1, tmp2, tmp3;

    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    phi.SetSize(dim,dim);
    Gradphi.SetSize(dim, dim, dim);
    Gradu.SetSize(dim,dim);
    dNdeta_u.SetSize(dof_u,dim);
    dNdx_u.SetSize(dof_u,dim);
    dNdeta_phi.SetSize(dof_phi,dim);
    dNdx_phi.SetSize(dof_phi,dim);
    N_phi.SetSize(dof_phi);
    F.SetSize(dim,dim);
    chi.SetSize(dim,dim);
    SS.SetSize(dim,dim);
    M.SetSize(dim,dim,dim);
    dMdu.SetSize(dim*dim*dim,dof_u*dim);
    dSSdu.SetSize(dim*dim,dof_u*dim);
    tmp1.SetSize(dim,dim,dim);
    tmp2.SetSize(dim,dim,dim);
    tmp3.SetSize(dim,dim,dim);
    tmp4.SetSize(dim*dim*dim,dof_u*dim);
    tmp5.SetSize(dim*dim*dim,dof_u*dim);
    tmp6.SetSize(dim,dim);
    tmp7.SetSize(dim*dim,dof_u*dim);
    tmp8.SetSize(dim*dim,dof_u*dim);
    tmp9.SetSize(dim,dim);
    elgradmat.SetSize(dof_phi*dim*dim, dof_u*dim);

    int order = (el[0]->GetOrder() >= el[1]->GetOrder()) ? el[0]->GetOrder() : el[1]->GetOrder();
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Initialize element matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u);
        mfem::Mult(dNdeta_u, Tr.InverseJacobian(), dNdx_u);
        el[1]->CalcDShape(int_point, dNdeta_phi);
        mfem::Mult(dNdeta_phi, Tr.InverseJacobian(), dNdx_phi);
        el[1]->CalcShape(int_point, N_phi);

        eta = MicroMat->Get_eta()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu = MicroMat->Get_nu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa = MicroMat->Get_kappa()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau = MicroMat->Get_tau()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma = MicroMat->Get_sigma()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau1 = MicroMat->Get_tau1()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau2 = MicroMat->Get_tau2()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau3 = MicroMat->Get_tau3()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau4 = MicroMat->Get_tau4()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau5 = MicroMat->Get_tau5()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau6 = MicroMat->Get_tau6()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau7 = MicroMat->Get_tau7()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau8 = MicroMat->Get_tau8()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau9 = MicroMat->Get_tau9()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau10 = MicroMat->Get_tau10()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau11 = MicroMat->Get_tau11()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute the gradients and deformation tensors
        Gradu = 0.;
        phi = 0.;
        Gradphi = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu(i,j) += dNdx_u(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F(i,j) = Gradu(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi(i,j,k) += dNdx_phi(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi(i,j) = phi(i,j) + static_cast<double>(i==j);
            }
        }

        // Compute M
        M = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        M(m,n,p) += tau1*(Gradphi(q,m,q)*(n==p)+Gradphi(n,q,q)*(m==p));
                        M(m,n,p) += tau2*(Gradphi(q,q,m)*(n==p)+Gradphi(p,q,q)*(m==n));
                        M(m,n,p) += tau3*Gradphi(m,q,q)*(n==p);
                        M(m,n,p) += tau4*Gradphi(q,n,q)*(m==p);
                        M(m,n,p) += tau5*(Gradphi(q,q,n)*(m==p)+Gradphi(q,p,q)*(m==n));
                        M(m,n,p) += tau6*Gradphi(q,q,p)*(m==n);
                        M(m,n,p) += tau7*Gradu(q,m)*Gradphi(q,n,p);
                        M(m,n,p) += tau8*(Gradu(q,n)*Gradphi(q,p,m)+Gradu(q,p)*Gradphi(q,m,n));
                        M(m,n,p) += tau9*Gradu(q,p)*Gradphi(q,n,m);
                        M(m,n,p) += tau10*Gradu(q,m)*Gradphi(q,p,n);
                        M(m,n,p) += tau11*Gradu(q,n)*Gradphi(q,m,p);
                        
                        for (int r=0; r<dim; r++)
                        {
                            M(m,n,p) += tau1*(Gradu(r,q)*Gradphi(r,m,q)*(n==p)+Gradu(r,n)*Gradphi(r,q,q)*(m==p));
                            M(m,n,p) += tau2*(Gradu(r,q)*Gradphi(r,q,m)*(n==p)+Gradu(r,p)*Gradphi(r,q,q)*(m==n));
                            M(m,n,p) += tau3*Gradu(r,m)*Gradphi(r,q,q)*(n==p);
                            M(m,n,p) += tau4*Gradu(r,q)*Gradphi(r,n,q)*(m==p);
                            M(m,n,p) += tau5*(Gradu(r,q)*Gradphi(r,q,n)*(m==p)+Gradu(r,q)*Gradphi(r,p,q)*(m==n));
                            M(m,n,p) += tau6*Gradu(r,q)*Gradphi(r,q,p)*(m==n);
                        }
                    }
                    M(m,n,p) += tau7*Gradphi(m,n,p);
                    M(m,n,p) += tau8*(Gradphi(n,p,m)+Gradphi(p,m,n));
                    M(m,n,p) += tau9*Gradphi(p,n,m);
                    M(m,n,p) += tau10*Gradphi(m,p,n);
                    M(m,n,p) += tau11*Gradphi(n,m,p);
                }
            }   
        }

        // Compute SIGMA - S = SS
        SS = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                SS(q,m) += sigma*(Gradu(q,m)+Gradu(m,q));
                SS(q,m) += (kappa-sigma)*(phi(q,m)+Gradu(m,q));
                SS(q,m) += (nu-sigma)*(phi(m,q)+Gradu(q,m));

                for (int p=0; p<dim; p++)
                {
                    SS(q,m) += tau*Gradu(p,p)*(q==m);
                    SS(q,m) += sigma*Gradu(p,q)*Gradu(p,m);
                    SS(q,m) += (eta-tau)*(phi(p,p)+Gradu(p,p))*(q==m);
                    SS(q,m) += (kappa-sigma)*Gradu(p,q)*phi(p,m);
                    SS(q,m) += (nu-sigma)*Gradu(p,m)*phi(p,q);

                    for (int r=0; r<dim; r++)
                    {
                        SS(q,m) += tau*(Gradu(r,p)*Gradu(r,p)/2.)*(q==m);
                        SS(q,m) += (eta-tau)*phi(r,p)*Gradu(r,p)*(q==m);
                    }
                }
            }
        }

        dMdu = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int v=0; v<dim; v++)
                    {
                        for (int H=0; H<dof_u; H++)
                        {
                            for (int q=0; q<dim; q++)
                            {
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau1*dNdx_u(H,q)*Gradphi(v,m,q)*(n==p);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau1*dNdx_u(H,n)*Gradphi(v,q,q)*(m==p);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau2*dNdx_u(H,q)*Gradphi(v,q,m)*(n==p);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau2*dNdx_u(H,p)*Gradphi(v,q,q)*(m==n);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau3*dNdx_u(H,m)*Gradphi(v,q,q)*(n==p);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau4*dNdx_u(H,q)*Gradphi(v,n,q)*(m==p);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau5*dNdx_u(H,q)*Gradphi(v,q,n)*(m==p);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau5*dNdx_u(H,q)*Gradphi(v,p,q)*(m==n);
                                dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau6*dNdx_u(H,q)*Gradphi(v,q,p)*(m==n);
                            }
                            dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau7*dNdx_u(H,m)*Gradphi(v,n,p);
                            dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau8*dNdx_u(H,n)*Gradphi(v,p,m);
                            dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau8*dNdx_u(H,p)*Gradphi(v,m,n);
                            dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau9*dNdx_u(H,p)*Gradphi(v,n,m);
                            dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau10*dNdx_u(H,m)*Gradphi(v,p,n);
                            dMdu((dim*dim*m+dim*n+p),(v*dof_u+H)) += tau11*dNdx_u(H,n)*Gradphi(v,m,p);
                        }
                    }
                }
            }
        }

        dSSdu = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        dSSdu((q*dim+m),(v*dof_u+H)) += tau*dNdx_u(H,v)*(q==m);
                        dSSdu((q*dim+m),(v*dof_u+H)) += sigma*(dNdx_u(H,m)*(q==v)+dNdx_u(H,q)*(m==v));
                        dSSdu((q*dim+m),(v*dof_u+H)) += sigma*(dNdx_u(H,q)*Gradu(v,m)+Gradu(v,q)*dNdx_u(H,m));
                        dSSdu((q*dim+m),(v*dof_u+H)) += (eta-tau)*dNdx_u(H,v)*(q==m);
                        dSSdu((q*dim+m),(v*dof_u+H)) += (kappa-sigma)*(dNdx_u(H,q)*(m==v)+dNdx_u(H,q)*phi(v,m));
                        dSSdu((q*dim+m),(v*dof_u+H)) += (nu-sigma)*(dNdx_u(H,m)*(q==v)+dNdx_u(H,m)*phi(v,q));

                        for (int p=0; p<dim; p++)
                        {
                            dSSdu((q*dim+m),(v*dof_u+H)) += tau*dNdx_u(H,p)*Gradu(v,p)*(q==m);
                            dSSdu((q*dim+m),(v*dof_u+H)) += (eta-tau)*dNdx_u(H,p)*phi(v,p)*(q==m);

                        }
                    }
                }
            }
        }

        // Transform M by chi
        tmp1 = 0.;
        for (int k=0; k<dim; k++)
        {
            for(int m=0; m<dim; m++)
            {
                for (int n=0; n<dim; n++)
                {
                    for (int p=0; p<dim; p++)
                    {
                        tmp1(m,n,k) += M(m,n,p)*chi(k,p);
                    }
                }
            }
        }

        // Part D of formulation
        tmp2 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int k=0; k<dim; k++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        tmp2(m,j,k) += F(j,n)*tmp1(m,n,k);
                    }
                }
            }
        }

        // Part F of formulation
        tmp3 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int k=0; k<dim; k++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp3(i,n,k) += F(i,m)*tmp1(m,n,k);
                    }
                }
            }
        }

        // Part G of the formulation
        tmp4 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int vH=0; vH<(dim*dof_u); vH++)
                    {
                        for (int m=0; m<dim; m++)
                        {
                            tmp4((dim*dim*i+dim*n+p),vH) += F(i,m)*dMdu((dim*dim*m+dim*n+p),vH);
                        }
                    }
                }
            }
        }
        tmp5 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int vH=0; vH<(dim*dof_u); vH++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            tmp5((dim*dim*i+dim*j+p),vH) += F(j,n)*tmp4((dim*dim*i+dim*n+p),vH);
                        }
                    }
                }
            }
        }
        tmp4 = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int vH=0; vH<(dim*dof_u); vH++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            tmp4((dim*dim*i+dim*j+k),vH) += tmp5((dim*dim*i+dim*j+p),vH)*chi(k,p);
                        }
                    }
                }
            }
        }

        // Part H of the formulation
        mfem::MultABt(SS,F,tmp6);

        // Part M of the formulation
        tmp7 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        tmp7((j*dim+m),vH) += F(j,q)*dSSdu((q*dim+m),vH);
                    }
                }
            }
        }
        tmp8 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp8((j*dim+i),vH) += tmp7((j*dim+m),vH)*F(i,m);
                    }
                }
            }
        }

        // Part N of the formulation
        mfem::Mult(F,SS,tmp9);

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    for (int v=0; v<dim; v++)
                    {
                        for (int H=0; H<dof_u; H++)
                        {
                            for (int k=0; k<dim; k++) // q for part H, m for part N
                            {
                                for (int m=0; m<dim; m++) // n for part F
                                {
                                    elgradmat(((i*dim+j)*dof_phi+B),(v*dof_u+H)) += dNdx_phi(B,k)*(i==v)*dNdx_u(H,m)*tmp2(m,j,k);
                                    elgradmat(((i*dim+j)*dof_phi+B),(v*dof_u+H)) += dNdx_phi(B,k)*(j==v)*dNdx_u(H,m)*tmp3(i,m,k);
                                }
                                elgradmat(((i*dim+j)*dof_phi+B),(v*dof_u+H)) += dNdx_phi(B,k)*tmp4((dim*dim*i+dim*j+k),(v*dof_u+H));
                                elgradmat(((i*dim+j)*dof_phi+B),(v*dof_u+H)) += N_phi(B)*dNdx_u(H,k)*(j==v)*tmp6(k,i);
                                elgradmat(((i*dim+j)*dof_phi+B),(v*dof_u+H)) += N_phi(B)*tmp9(j,k)*dNdx_u(H,k)*(i==v);
                            }
                            elgradmat(((i*dim+j)*dof_phi+B),(v*dof_u+H)) += N_phi(B)*tmp8((j*dim+i),(v*dof_u+H));
                        }
                    }
                }
            }
        }
    }
}

void ComputeFiniteDeformationBAMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                MicromorphicMaterial* MicroMat,
                                                mfem::DenseMatrix& elgradmat)
{
    double eta, nu, kappa, tau, sigma, tau1, tau2, tau3;
    double tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    mfem::Vector N_phi;
    mfem::DenseMatrix phi, Gradu, F, chi, SS, dMdphi, dSSdphi;
    mfem::DenseMatrix dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi, tmp1, tmp2, tmp5, tmp6;
    mfem::DenseTensor Gradphi, M, tmp3, tmp4;

    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    phi.SetSize(dim,dim);
    Gradphi.SetSize(dim, dim, dim);
    Gradu.SetSize(dim,dim);
    dNdeta_u.SetSize(dof_u,dim);
    dNdx_u.SetSize(dof_u,dim);
    dNdeta_phi.SetSize(dof_phi,dim);
    dNdx_phi.SetSize(dof_phi,dim);
    N_phi.SetSize(dof_phi);
    F.SetSize(dim,dim);
    chi.SetSize(dim,dim);
    SS.SetSize(dim,dim);
    M.SetSize(dim,dim,dim);
    dMdphi.SetSize(dim*dim*dim,dof_phi*dim*dim);
    dSSdphi.SetSize(dim*dim,dof_phi*dim*dim);
    tmp1.SetSize(dim*dim*dim,dof_phi*dim*dim);
    tmp2.SetSize(dim*dim*dim,dof_phi*dim*dim);
    tmp3.SetSize(dim,dim,dim);
    tmp4.SetSize(dim,dim,dim);
    tmp5.SetSize(dim*dim,dof_phi*dim*dim);
    tmp6.SetSize(dim*dim,dof_phi*dim*dim);
    elgradmat.SetSize(dof_phi*dim*dim, dof_phi*dim*dim);

    int order = (el[0]->GetOrder() >= el[1]->GetOrder()) ? el[0]->GetOrder() : el[1]->GetOrder();
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Initialize element matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u);
        mfem::Mult(dNdeta_u, Tr.InverseJacobian(), dNdx_u);
        el[1]->CalcDShape(int_point, dNdeta_phi);
        mfem::Mult(dNdeta_phi, Tr.InverseJacobian(), dNdx_phi);
        el[1]->CalcShape(int_point, N_phi);

        eta = MicroMat->Get_eta()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu = MicroMat->Get_nu()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa = MicroMat->Get_kappa()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau = MicroMat->Get_tau()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma = MicroMat->Get_sigma()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau1 = MicroMat->Get_tau1()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau2 = MicroMat->Get_tau2()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau3 = MicroMat->Get_tau3()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau4 = MicroMat->Get_tau4()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau5 = MicroMat->Get_tau5()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau6 = MicroMat->Get_tau6()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau7 = MicroMat->Get_tau7()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau8 = MicroMat->Get_tau8()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau9 = MicroMat->Get_tau9()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau10 = MicroMat->Get_tau10()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau11 = MicroMat->Get_tau11()->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute the gradients and deformation tensors
        Gradu = 0.;
        phi = 0.;
        Gradphi = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu(i,j) += dNdx_u(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F(i,j) = Gradu(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi(i,j,k) += dNdx_phi(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi(i,j) = phi(i,j) + static_cast<double>(i==j);
            }
        }

        // Compute M
        M = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        M(m,n,p) += tau1*(Gradphi(q,m,q)*(n==p)+Gradphi(n,q,q)*(m==p));
                        M(m,n,p) += tau2*(Gradphi(q,q,m)*(n==p)+Gradphi(p,q,q)*(m==n));
                        M(m,n,p) += tau3*Gradphi(m,q,q)*(n==p);
                        M(m,n,p) += tau4*Gradphi(q,n,q)*(m==p);
                        M(m,n,p) += tau5*(Gradphi(q,q,n)*(m==p)+Gradphi(q,p,q)*(m==n));
                        M(m,n,p) += tau6*Gradphi(q,q,p)*(m==n);
                        M(m,n,p) += tau7*Gradu(q,m)*Gradphi(q,n,p);
                        M(m,n,p) += tau8*(Gradu(q,n)*Gradphi(q,p,m)+Gradu(q,p)*Gradphi(q,m,n));
                        M(m,n,p) += tau9*Gradu(q,p)*Gradphi(q,n,m);
                        M(m,n,p) += tau10*Gradu(q,m)*Gradphi(q,p,n);
                        M(m,n,p) += tau11*Gradu(q,n)*Gradphi(q,m,p);
                        
                        for (int r=0; r<dim; r++)
                        {
                            M(m,n,p) += tau1*(Gradu(r,q)*Gradphi(r,m,q)*(n==p)+Gradu(r,n)*Gradphi(r,q,q)*(m==p));
                            M(m,n,p) += tau2*(Gradu(r,q)*Gradphi(r,q,m)*(n==p)+Gradu(r,p)*Gradphi(r,q,q)*(m==n));
                            M(m,n,p) += tau3*Gradu(r,m)*Gradphi(r,q,q)*(n==p);
                            M(m,n,p) += tau4*Gradu(r,q)*Gradphi(r,n,q)*(m==p);
                            M(m,n,p) += tau5*(Gradu(r,q)*Gradphi(r,q,n)*(m==p)+Gradu(r,q)*Gradphi(r,p,q)*(m==n));
                            M(m,n,p) += tau6*Gradu(r,q)*Gradphi(r,q,p)*(m==n);
                        }
                    }
                    M(m,n,p) += tau7*Gradphi(m,n,p);
                    M(m,n,p) += tau8*(Gradphi(n,p,m)+Gradphi(p,m,n));
                    M(m,n,p) += tau9*Gradphi(p,n,m);
                    M(m,n,p) += tau10*Gradphi(m,p,n);
                    M(m,n,p) += tau11*Gradphi(n,m,p);
                }
            }   
        }

        dMdphi = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int v=0; v<dim; v++)
                    {
                        for (int w=0; w<dim; w++)
                        {
                            for (int H=0; H<dof_phi; H++)
                            {
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau1*dNdx_phi(H,v)*(m==w)*(n==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau1*dNdx_phi(H,w)*(n==v)*(m==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau1*Gradu(v,n)*dNdx_phi(H,w)*(m==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau2*dNdx_phi(H,m)*(v==w)*(n==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau2*Gradu(v,w)*dNdx_phi(H,m)*(n==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau2*dNdx_phi(H,w)*(p==v)*(m==n);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau2*Gradu(v,p)*dNdx_phi(H,w)*(m==n);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau3*dNdx_phi(H,w)*(m==v)*(n==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau3*Gradu(v,m)*dNdx_phi(H,w)*(n==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau4*dNdx_phi(H,v)*(n==w)*(m==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau5*dNdx_phi(H,n)*(v==w)*(m==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau5*Gradu(v,w)*dNdx_phi(H,n)*(m==p);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau5*dNdx_phi(H,v)*(p==w)*(m==n);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau6*dNdx_phi(H,p)*(v==w)*(m==n);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau6*Gradu(v,w)*dNdx_phi(H,p)*(m==n);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau7*dNdx_phi(H,p)*(m==v)*(n==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau7*Gradu(v,m)*dNdx_phi(H,p)*(n==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau8*dNdx_phi(H,m)*(v==n)*(p==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau8*Gradu(v,n)*dNdx_phi(H,m)*(p==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau8*dNdx_phi(H,n)*(p==v)*(m==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau8*Gradu(v,p)*dNdx_phi(H,n)*(m==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau9*dNdx_phi(H,m)*(p==v)*(n==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau9*Gradu(v,p)*dNdx_phi(H,m)*(n==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau10*dNdx_phi(H,n)*(m==v)*(p==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau10*Gradu(v,m)*dNdx_phi(H,n)*(p==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau11*dNdx_phi(H,p)*(n==v)*(m==w);
                                dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau11*Gradu(v,n)*dNdx_phi(H,p)*(m==w);

                                for (int q=0; q<dim; q++)
                                {
                                    dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau1*Gradu(v,q)*dNdx_phi(H,q)*(m==w)*(n==p);
                                    dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau4*Gradu(v,q)*dNdx_phi(H,q)*(n==w)*(m==p);
                                    dMdphi((dim*dim*m+dim*n+p),((v*dim+w)*dof_phi+H)) += tau5*Gradu(v,q)*dNdx_phi(H,q)*(p==w)*(m==n);
                                }
                            }
                        }
                    }
                }
            }
        }

        dSSdphi = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int v=0; v<dim; v++)
                {
                    for (int w=0; w<dim; w++)
                    {
                        for (int H=0; H<dof_phi; H++)
                        {
                            dSSdphi((q*dim+m),((v*dim+w)*dof_phi+H)) += (eta-tau)*N_phi[H]*((v==w)+Gradu(v,w))*(q==m);
                            dSSdphi((q*dim+m),((v*dim+w)*dof_phi+H)) += (kappa-sigma)*N_phi[H]*((q==v)+Gradu(v,q))*(m==w);
                            dSSdphi((q*dim+m),((v*dim+w)*dof_phi+H)) += (nu-sigma)*N_phi[H]*((m==v)+Gradu(v,m))*(q==w);
                        }
                    }
                }
            }
        }

        // Part O of the formulation
        tmp1 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                    {
                        for (int m=0; m<dim; m++)
                        {
                            tmp1((dim*dim*i+dim*n+p),vwH) += F(i,m)*dMdphi((dim*dim*m+dim*n+p),vwH);
                        }
                    }
                }
            }
        }
        tmp2 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            tmp2((dim*dim*i+dim*j+p),vwH) += F(j,n)*tmp1((dim*dim*i+dim*n+p),vwH);
                        }
                    }
                }
            }
        }
        tmp1 = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                { 
                    for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            tmp1((dim*dim*i+dim*j+k),vwH) += tmp2((dim*dim*i+dim*j+p),vwH)*chi(k,p);
                        }
                    }
                }
            }
        }

        // Part P of the formulation
        tmp3 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp3(i,n,p) += F(i,m)*M(m,n,p);
                    }
                }
            }
        }
        tmp4 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        tmp4(i,j,p) += F(j,n)*tmp3(i,n,p);
                    }
                }
            }
        }

        // Part Q of the formulation
        tmp5 = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int q=0; q<dim; q++)
                    {
                       tmp5((j*dim+m),vwH) += F(j,q)*dSSdphi((dim*q+m),vwH);
                    }
                }
            }
        }
        tmp6 = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int m=0; m<dim; m++)
                    {  
                        tmp6((j*dim+i),vwH) += tmp5((dim*j+m),vwH)*F(i,m); 
                    }
                }   
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    for (int v=0; v<dim; v++)
                    {
                        for (int w=0; w<dim; w++)
                        {
                            for (int H=0; H<dof_phi; H++)
                            {
                                for (int k=0; k<dim; k++)
                                {
                                    elgradmat(((dim*i+j)*dof_phi+B),((dim*v+w)*dof_phi+H)) += dNdx_phi(B,k)*tmp1((dim*dim*i+dim*j+k),((dim*v+w)*dof_phi+H));   
                                }
                                elgradmat(((dim*i+j)*dof_phi+B),((dim*v+w)*dof_phi+H)) += dNdx_phi(B,v)*tmp4(i,j,w)*N_phi[H];
                                elgradmat(((dim*i+j)*dof_phi+B),((dim*v+w)*dof_phi+H)) += N_phi[B]*tmp6((j*dim+i),((dim*v+w)*dof_phi+H));
                            }
                        }
                    }
                }
            }
        }
    }
}

using FDMI = FiniteDeformationMicromorphicIntegrator;

FDMI::FiniteDeformationMicromorphicIntegrator(MicromorphicMaterial& material)
{
    MFEM_VERIFY(material.GetMaterialDescription() == Formulation::Eringen, 
                "Finite deformation micromorphic elasticity is only compatible with Eringen's material properties.");
    material_ = &material;
}

void FDMI::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec)
{
    ComputeFiniteDeformationBLMResidual(el, Tr, elfun, material_, *elvec[0]);
    ComputeFiniteDeformationBAMResidual(el, Tr, elfun, material_, *elvec[1]);
}

void FDMI::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{
    ComputeFiniteDeformationBLMuGradient(el, Tr, elfun, material_, *elmats(0,0));
    ComputeFiniteDeformationBLMphiGradient(el, Tr, elfun, material_, *elmats(0,1));
    ComputeFiniteDeformationBAMuGradient(el, Tr, elfun, material_, *elmats(1,0));
    ComputeFiniteDeformationBAMphiGradient(el, Tr, elfun, material_, *elmats(1,1));
}
