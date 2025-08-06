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
        eta = material->Get_b1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu = material->Get_b2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa = material->Get_b3()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau = material->Get_g1()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        sigma = material->Get_g2()->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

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
