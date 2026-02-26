#include "MicromorphicIntegrator.hpp"

using MI = MicromorphicIntegrator;

MI::MicromorphicIntegrator(IsotropicMicromorphicMaterial& material, Block block)
{
    mat_des_ = material.GetMaterialDescription();
    material_ = &material;
    block_ = block;
}

void MI::AssembleMindlinTopLeftElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int dof = el.GetDof();
    int dim = el.GetDim();
    
    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);
    elmat.SetSize(dim*dof);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    elmat = 0.;
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        
        lambda_ = material_->GetMatProp("lambda")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        mu_ = material_->GetMatProp("mu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g1_ = material_->GetMatProp("g1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g2_ = material_->GetMatProp("g2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                I = dof*i+B;
                for (int m=0; m<dim; m++)
                {
                    for (int A=0; A<dof; A++)
                    {
                        J = dof*m+A;
                        for (int j=0; j<dim; j++)
                        {
                            elmat(I,J) += dNdx_(B,j)*dNdx_(A,j)*(i==m)*(mu_+b2_+2.*g2_);
                            elmat(I,J) += dNdx_(B,j)*dNdx_(A,i)*(j==m)*(mu_+b3_+2.*g2_);
                            elmat(I,J) += dNdx_(B,j)*dNdx_(A,m)*(i==j)*(lambda_+b1_+2.*g1_);
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleEringenTopLeftElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int dof = el.GetDof();
    int dim = el.GetDim();
    
    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);
    elmat.SetSize(dim*dof, dim*dof);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    elmat = 0.;
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        
        lambda_ = material_->GetMatProp("lambda")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        mu_ = material_->GetMatProp("mu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                I = dof*i+B;
                for (int m=0; m<dim; m++)
                {
                    for (int A=0; A<dof; A++)
                    {
                        J = dof*m+A;
                        for (int j=0; j<dim; j++)
                        {
                            elmat(I,J) += dNdx_(B,j)*dNdx_(A,j)*(i==m)*(mu_+sigma_+kappa_);
                            elmat(I,J) += dNdx_(B,j)*dNdx_(A,i)*(j==m)*(mu_+sigma_+nu_);
                            elmat(I,J) += dNdx_(B,j)*dNdx_(A,m)*(i==j)*(lambda_+tau_+eta_);
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleMindlinBottomRightElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int dof = el.GetDof();
    int dim = el.GetDim();
    
    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);
    N_.SetSize(dof);
    elmat.SetSize(dim*dim*dof);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    elmat = 0.;
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        el.CalcShape(int_point, N_);

        b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A8_ = material_->GetMatProp("A8")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A10_ = material_->GetMatProp("A10")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A11_ = material_->GetMatProp("A11")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A13_ = material_->GetMatProp("A13")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A14_ = material_->GetMatProp("A14")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A15_ = material_->GetMatProp("A15")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
    
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof; B++)
                {
                    I = (dim*i+j)*dof+B;
                    for (int m=0; m<dim; m++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            for (int A=0; A<dof; A++)
                            {
                                J = (dim*m+n)*dof+A;
                                for (int k=0; k<dim; k++)
                                {
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(k==m)*(i==j)*A1_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(m==n)*(j==k)*A1_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(m==n)*(i==k)*A2_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(k==n)*(i==j)*A2_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(m==n)*(i==j)*A3_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(i==m)*(j==k)*A4_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(i==n)*(j==k)*A5_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(j==m)*(i==k)*A5_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(j==n)*(i==k)*A8_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(i==m)*(j==n)*A10_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(j==m)*(k==n)*A11_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(k==m)*(i==n)*A11_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(i==m)*(k==n)*A13_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(j==m)*(i==n)*A14_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(k==m)*(j==n)*A15_;
                                }
                                elmat(I,J) += N_(B)*N_(A)*(i==m)*(j==n)*b2_;
                                elmat(I,J) += N_(B)*N_(A)*(j==m)*(i==n)*b3_;
                                elmat(I,J) += N_(B)*N_(A)*(m==n)*(i==j)*b1_;
                            }
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleEringenBottomRightElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int dof = el.GetDof();
    int dim = el.GetDim();
    
    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);
    N_.SetSize(dof);
    elmat.SetSize(dim*dim*dof);
    
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    elmat = 0.;
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        el.CalcShape(int_point, N_);

        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau1_ = material_->GetMatProp("tau1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau2_ = material_->GetMatProp("tau2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau3_ = material_->GetMatProp("tau3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau4_ = material_->GetMatProp("tau4")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau5_ = material_->GetMatProp("tau5")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau6_ = material_->GetMatProp("tau6")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau7_ = material_->GetMatProp("tau7")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau8_ = material_->GetMatProp("tau8")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau9_ = material_->GetMatProp("tau9")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau10_ = material_->GetMatProp("tau10")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau11_ = material_->GetMatProp("tau11")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
    
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof; B++)
                {
                    I = (dim*i+j)*dof+B;
                    for (int m=0; m<dim; m++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            for (int A=0; A<dof; A++)
                            {
                                J = (dim*m+n)*dof+A;
                                for (int k=0; k<dim; k++)
                                {
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(k==m)*(i==j)*tau1_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(m==n)*(j==k)*tau1_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(k==n)*(i==j)*tau2_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(m==n)*(i==k)*tau2_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(m==n)*(i==j)*tau3_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(i==m)*(k==j)*tau4_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(i==n)*(j==k)*tau5_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(j==m)*(i==k)*tau5_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(j==n)*(i==k)*tau6_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(i==m)*(j==n)*tau7_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(j==m)*(k==n)*tau8_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(k==m)*(i==n)*tau8_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(i==m)*(k==n)*tau9_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(j==m)*(i==n)*tau10_;
                                    elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(k==m)*(j==n)*tau11_;
                                }
                                elmat(I,J) += N_(B)*N_(A)*(i==m)*(j==n)*(kappa_-sigma_);
                                elmat(I,J) += N_(B)*N_(A)*(j==m)*(i==n)*(nu_-sigma_);
                                elmat(I,J) += N_(B)*N_(A)*(m==n)*(i==j)*(eta_-tau_);
                            }
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                mfem::DenseMatrix& elmat)
{
    if (block_ == Block::TopLeft)
    {
        if (mat_des_ == MaterialDescription::IsotropicMindlin) 
        { 
            AssembleMindlinTopLeftElementMatrix(el, Tr, elmat);
        }
        else if (mat_des_ == MaterialDescription::IsotropicEringen)
        {
            AssembleEringenTopLeftElementMatrix(el, Tr, elmat);
        }
        else {MFEM_ABORT("Unrecognized formulation type in BilinearForm assembly.");}
    }
    else if (block_ == Block::BottomRight)
    {
        if (mat_des_ == MaterialDescription::IsotropicMindlin)
        {
            AssembleMindlinBottomRightElementMatrix(el, Tr, elmat);
        }
        else if (mat_des_ == MaterialDescription::IsotropicEringen)
        {
            AssembleEringenBottomRightElementMatrix(el, Tr, elmat);
        }
        else {MFEM_ABORT("Unrecognized formulation type in BilinearForm assembly.");}        
    }
    else {MFEM_ABORT("Expected Block::TopLeft or Block::BottomRight for BilinearForm assembly.");}
}

void MI::AssembleMindlinTopRightElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                                mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();

    dNdeta_.SetSize(test_dof, dim);
    dNdx_.SetSize(test_dof, dim);
    N_.SetSize(trial_dof);
    elmat.SetSize(test_dof*dim, trial_dof*dim*dim);
    
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    elmat = 0.;
    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g1_ = material_->GetMatProp("g1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g2_ = material_->GetMatProp("g2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        trial_fe.CalcShape(int_point, N_);

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<test_dof; B++)
            {
                I = i*test_dof+B;
                for (int m=0; m<dim; m++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            J= (m*dim+n)*trial_dof+A;
                            for (int j=0; j<dim; j++)
                            {
                                elmat(I,J) -= dNdx_(B,j)*N_(A)*(i==m)*(j==n)*(b2_+g2_);
                                elmat(I,J) -= dNdx_(B,j)*N_(A)*(j==m)*(i==n)*(b3_+g2_);
                                elmat(I,J) -= dNdx_(B,j)*N_(A)*(m==n)*(i==j)*(b1_+g1_);
                            }
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleEringenTopRightElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                                mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();
    
    dNdeta_.SetSize(test_dof, dim);
    dNdx_.SetSize(test_dof, dim);
    N_.SetSize(trial_dof);
    elmat.SetSize(test_dof*dim, trial_dof*dim*dim);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    elmat = 0.;
    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        trial_fe.CalcShape(int_point, N_);

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<test_dof; B++)
            {
                I = i*test_dof+B;
                for (int m=0; m<dim; m++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            J = (m*dim+n)*trial_dof+A;
                            for (int j=0; j<dim; j++)
                            {
                                elmat(I,J) += dNdx_(B,j)*N_(A)*(i==m)*(j==n)*nu_;
                                elmat(I,J) += dNdx_(B,j)*N_(A)*(j==m)*(i==n)*kappa_;
                                elmat(I,J) += dNdx_(B,j)*N_(A)*(m==n)*(i==j)*eta_;
                            }
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleMindlinBottomLeftElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                                mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();

    dNdeta_.SetSize(trial_dof, dim);
    dNdx_.SetSize(trial_dof, dim);
    N_.SetSize(test_dof);
    elmat.SetSize(test_dof*dim*dim, trial_dof*dim);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    elmat = 0.;
    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g1_ = material_->GetMatProp("g1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g2_ = material_->GetMatProp("g2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcShape(int_point, N_);
        trial_fe.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<test_dof; B++)
                {
                    I = (dim*i+j)*test_dof+B;
                    for (int m=0; m<dim; m++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            J = m*trial_dof+A;
                            elmat(I,J) -= N_(B)*dNdx_(A,j)*(i==m)*(b2_+g2_);
                            elmat(I,J) -= N_(B)*dNdx_(A,i)*(j==m)*(b3_+g2_);
                            elmat(I,J) -= N_(B)*dNdx_(A,m)*(i==j)*(b1_+g1_);
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleEringenBottomLeftElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                                mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();

    dNdeta_.SetSize(trial_dof, dim);
    dNdx_.SetSize(trial_dof, dim);
    N_.SetSize(test_dof);
    elmat.SetSize(test_dof*dim*dim, trial_dof*dim);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());

    elmat = 0.;
    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        test_fe.CalcShape(int_point, N_);
        trial_fe.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<test_dof; B++)
                {
                    I = (dim*i+j)*test_dof+B;
                    for (int m=0; m<dim; m++)
                    {
                        for (int A=0; A<trial_dof; A++)
                        {
                            J = m*trial_dof+A;
                            elmat(I,J) += N_(B)*dNdx_(A,j)*(i==m)*nu_;
                            elmat(I,J) += N_(B)*dNdx_(A,i)*(j==m)*kappa_;
                            elmat(I,J) += N_(B)*dNdx_(A,m)*(i==j)*eta_;
                        }
                    }
                }
            }
        }
    }
}

void MI::AssembleElementMatrix2(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    if(block_ == Block::TopRight)
    {
        if (mat_des_ == MaterialDescription::IsotropicMindlin)
        {
            AssembleMindlinTopRightElementMatrix(trial_fe, test_fe, Tr, elmat);
        }
        else if (mat_des_ == MaterialDescription::IsotropicEringen)
        {
            AssembleEringenTopRightElementMatrix(trial_fe, test_fe, Tr, elmat);
        }
        else {MFEM_ABORT("Unrecognized formulation type in MixedBilinearForm assembly.");}
    }
    else if (block_ == Block::BottomLeft)
    {
        if (mat_des_ == MaterialDescription::IsotropicMindlin)
        {
            AssembleMindlinBottomLeftElementMatrix(trial_fe, test_fe, Tr, elmat);
        }
        else if (mat_des_ == MaterialDescription::IsotropicEringen)
        {
            AssembleEringenBottomLeftElementMatrix(trial_fe, test_fe, Tr, elmat);
        }
        else {MFEM_ABORT("Unrecognized formulation type in MixedBilinearForm assembly.");}
    }
    else{MFEM_ABORT("Expected Block::TopRight or Block::BottomLeft for MixedBilinearForm assembly.");}
}

using IFDMI = IsotropicFDMicromorphicIntegrator;

void IFDMI::ComputeFDBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                mfem::ElementTransformation& Tr, 
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                mfem::Vector& elresvec)
{
    int I; // Aux. index;
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    phi_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    tmp1_.SetSize(dim);
    elresvec.SetSize(dof_u*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elresvec = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        lambda_ = material_->GetMatProp("lambda")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        mu_ = material_->GetMatProp("mu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute phi, displacement gradient, and deformation gradient
        Gradu_ = 0.;
        phi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
            }
        }

        // Compute stress measure S
        S_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += (mu_+sigma_)*(Gradu_(k,m)+Gradu_(m,k));
                S_(k,m) += kappa_*(phi_(k,m)+Gradu_(m,k));
                S_(k,m) += nu_*(phi_(m,k)+Gradu_(k,m));

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) += (lambda_+tau_)*Gradu_(p,p)*(k==m);
                    S_(k,m) += (mu_+sigma_)*Gradu_(p,k)*Gradu_(p,m);
                    S_(k,m) += kappa_*Gradu_(p,k)*phi_(p,m);
                    S_(k,m) += nu_*Gradu_(p,m)*phi_(p,k);
                    S_(k,m) += eta_*(phi_(p,p)+Gradu_(p,p))*(k==m);

                    for (int r=0; r<dim; r++)
                    {
                        S_(k,m) += (lambda_+tau_)*(Gradu_(r,p)*Gradu_(r,p)/2.)*(k==m);
                        S_(k,m) += eta_*phi_(r,p)*Gradu_(r,p)*(k==m);
                    }
                }
            }
        }

        // Transform S
        mfem::MultABt(S_, F_, tmp1_);

        // Compute the residual vector
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                I = i*dof_u+B;
                for (int j=0; j<dim; j++)
                {
                    elresvec[I] += dNdx_u_(B,j)*tmp1_(j,i); // Transposed
                }
            }
        }
    }
}

void IFDMI::ComputeFDBAMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                mfem::ElementTransformation& Tr, 
                                                const mfem::Array<const mfem::Vector*>& elfun, 
                                                mfem::Vector& elresvec)
{
    int I; // Aux. index
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    dNdeta_phi_.SetSize(dof_phi, dim);
    dNdx_phi_.SetSize(dof_phi, dim);
    N_phi_.SetSize(dof_phi);
    phi_.SetSize(dim);
    Gradphi_.SetSize(dim, dim, dim);
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    S_.SetSize(dim);
    M_.SetSize(dim, dim, dim);
    tmp1_.SetSize(dim);
    tmp2_.SetSize(dim);
    tmp7_.SetSize(dim, dim, dim);
    tmp8_.SetSize(dim, dim, dim);
    elresvec.SetSize(dof_phi*dim*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elresvec = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcDShape(int_point, dNdeta_phi_);
        mfem::Mult(dNdeta_phi_, Tr.InverseJacobian(), dNdx_phi_);
        el[1]->CalcShape(int_point, N_phi_);

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau1_ = material_->GetMatProp("tau1")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau2_ = material_->GetMatProp("tau2")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau3_ = material_->GetMatProp("tau3")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau4_ = material_->GetMatProp("tau4")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau5_ = material_->GetMatProp("tau5")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau6_ = material_->GetMatProp("tau6")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau7_ = material_->GetMatProp("tau7")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau8_ = material_->GetMatProp("tau8")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau9_ = material_->GetMatProp("tau9")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau10_ = material_->GetMatProp("tau10")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau11_ = material_->GetMatProp("tau11")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute the gradients and deformation tensors
        Gradu_ = 0.;
        phi_ = 0.;
        Gradphi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi_(i,j,k) += dNdx_phi_(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi_(i,j) = phi_(i,j) + static_cast<double>(i==j);
            }
        }
                
        // Compute M
        M_ = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        M_(m,n,p) += tau1_*(Gradphi_(m,q,q)*(n==p)+Gradphi_(q,q,n)*(m==p));
                        M_(m,n,p) += tau2_*(Gradphi_(q,m,q)*(n==p)+Gradphi_(q,q,p)*(m==n));
                        M_(m,n,p) += tau3_*Gradphi_(q,q,m)*(n==p);
                        M_(m,n,p) += tau4_*Gradphi_(n,q,q)*(m==p);
                        M_(m,n,p) += tau5_*(Gradphi_(q,n,q)*(m==p)+Gradphi_(p,q,q)*(m==n));
                        M_(m,n,p) += tau6_*Gradphi_(q,p,q)*(m==n);
                        
                        // q = r in formulation
                        M_(m,n,p) += tau7_*Gradu_(q,n)*Gradphi_(q,p,m);
                        M_(m,n,p) += tau8_*(Gradu_(q,p)*Gradphi_(q,m,n)+Gradu_(q,m)*Gradphi_(q,n,p));
                        M_(m,n,p) += tau9_*Gradu_(q,n)*Gradphi_(q,m,p);
                        M_(m,n,p) += tau10_*Gradu_(q,p)*Gradphi_(q,n,m);
                        M_(m,n,p) += tau11_*Gradu_(q,m)*Gradphi_(q,p,n);
                        
                        for (int r=0; r<dim; r++)
                        {
                            M_(m,n,p) += tau1_*(Gradu_(r,m)*Gradphi_(r,q,q)*(n==p)+Gradu_(r,q)*Gradphi_(r,q,n)*(m==p));
                            M_(m,n,p) += tau2_*(Gradu_(r,q)*Gradphi_(r,m,q)*(n==p)+Gradu_(r,q)*Gradphi_(r,q,p)*(m==n));
                            M_(m,n,p) += tau3_*Gradu_(r,q)*Gradphi_(r,q,m)*(n==p);
                            M_(m,n,p) += tau4_*Gradu_(r,n)*Gradphi_(r,q,q)*(m==p);
                            M_(m,n,p) += tau5_*(Gradu_(r,q)*Gradphi_(r,n,q)*(m==p)+Gradu_(r,p)*Gradphi_(r,q,q)*(m==n));
                            M_(m,n,p) += tau6_*Gradu_(r,q)*Gradphi_(r,p,q)*(m==n);
                        }
                    }
                    M_(m,n,p) += tau7_*Gradphi_(n,p,m);
                    M_(m,n,p) += tau8_*(Gradphi_(p,m,n)+Gradphi_(m,n,p));
                    M_(m,n,p) += tau9_*Gradphi_(n,m,p);
                    M_(m,n,p) += tau10_*Gradphi_(p,n,m);
                    M_(m,n,p) += tau11_*Gradphi_(m,p,n);
                }
            }   
        }

        // Compute SIGMA - S
        S_ = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(q,m) += sigma_*(Gradu_(q,m)+Gradu_(m,q));
                S_(q,m) += (nu_-sigma_)*(phi_(q,m)+Gradu_(m,q));
                S_(q,m) += (kappa_-sigma_)*(phi_(m,q)+Gradu_(q,m));

                for (int p=0; p<dim; p++)
                {
                    S_(q,m) += tau_*Gradu_(p,p)*(q==m);
                    S_(q,m) += sigma_*Gradu_(p,q)*Gradu_(p,m);
                    S_(q,m) += (eta_-tau_)*(phi_(p,p)+Gradu_(p,p))*(q==m);
                    S_(q,m) += (nu_-sigma_)*Gradu_(p,q)*phi_(p,m);
                    S_(q,m) += (kappa_-sigma_)*Gradu_(p,m)*phi_(p,q);

                    for (int r=0; r<dim; r++)
                    {
                        S_(q,m) += tau_*(Gradu_(r,p)*Gradu_(r,p)/2.)*(q==m);
                        S_(q,m) += (eta_-tau_)*phi_(r,p)*Gradu_(r,p)*(q==m);
                    }
                }
            }
        }

        // Tensor multiplications to transform M
        tmp7_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        tmp7_(k,i,p) += F_(i,n)*M_(k,n,p);
                    }
                }
            }
        }
        tmp8_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int p=0; p<dim; p++)
                    {
                        tmp8_(k,i,j) += tmp7_(k,i,p)*chi_(j,p);
                    }
                }
            }
        }

        // Transform SIGMA - S
        mfem::Mult(F_, S_, tmp1_);
        mfem::MultABt(tmp1_, F_, tmp2_);

        // Compute the residual vector
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    I = (dim*i+j)*dof_phi+B;
                    for (int k=0; k<dim; k++)
                    {
                        elresvec[I] += dNdx_phi_(B,k)*tmp8_(k,i,j);
                    }
                    elresvec[I] += N_phi_(B)*tmp2_(j,i);
                }
            }
        }
    }
}

void IFDMI::ComputeFDBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    phi_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    dSdu_.SetSize(dim*dim, dof_u*dim);
    tmp1_.SetSize(dim*dim, dof_u*dim);
    elgradmat.SetSize(dof_u*dim, dof_u*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        lambda_ = material_->GetMatProp("lambda")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        mu_ = material_->GetMatProp("mu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute phi, displacement gradient, and deformation gradient
        Gradu_ = 0.;
        phi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
            }
        }

        // Compute stress measure S and its derivatives dSdu
        S_ = 0.;
        dSdu_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += (mu_+sigma_)*(Gradu_(k,m)+Gradu_(m,k));
                S_(k,m) += kappa_*(phi_(k,m)+Gradu_(m,k));
                S_(k,m) += nu_*(phi_(m,k)+Gradu_(k,m));

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) += (lambda_+tau_)*Gradu_(p,p)*(k==m);
                    S_(k,m) += (mu_+sigma_)*Gradu_(p,k)*Gradu_(p,m);
                    S_(k,m) += kappa_*Gradu_(p,k)*phi_(p,m);
                    S_(k,m) += nu_*Gradu_(p,m)*phi_(p,k);
                    S_(k,m) += eta_*(phi_(p,p)+Gradu_(p,p))*(k==m);

                    for (int r=0; r<dim; r++)
                    {
                        S_(k,m) += (lambda_+tau_)*(Gradu_(r,p)*Gradu_(r,p)/2.)*(k==m);
                        S_(k,m) += eta_*phi_(r,p)*Gradu_(r,p)*(k==m);
                    }
                }

                I = k*dim+m;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        dSdu_(I,J) += (lambda_+tau_)*dNdx_u_(H,v)*(k==m);
                        dSdu_(I,J) += (mu_+sigma_)*(dNdx_u_(H,m)*(k==v) + dNdx_u_(H,k)*(m==v));
                        dSdu_(I,J) += (mu_+sigma_)*(dNdx_u_(H,k)*Gradu_(v,m) + dNdx_u_(H,m)*Gradu_(v,k));
                        dSdu_(I,J) += eta_*dNdx_u_(H,v)*(k==m);
                        dSdu_(I,J) += kappa_*(dNdx_u_(H,k)*(m==v) + dNdx_u_(H,k)*phi_(v,m));
                        dSdu_(I,J) += nu_*(dNdx_u_(H,m)*(k==v) + dNdx_u_(H,m)*phi_(v,k));

                        for (int p=0; p<dim; p++)
                        {
                            dSdu_(I,J) += (lambda_+tau_)*dNdx_u_(H,p)*Gradu_(v,p)*(k==m);
                            dSdu_(I,J) += eta_*dNdx_u_(H,p)*phi_(v,p)*(k==m);
                        }
                    }
                }
            }
        }
        
        tmp1_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp1_((j*dim+i),vH) += dSdu_((j*dim+m),vH)*F_(i,m);
                    }
                }
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                I = i*dof_u+B;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        for (int j=0; j<dim; j++)
                        {
                            // Note that both tmp1 and S are transposed
                            elgradmat(I,J) += dNdx_u_(B,j)*tmp1_((j*dim+i),(v*dof_u+H));
                            for (int m=0; m<dim; m++)
                            {
                                elgradmat(I,J) += dNdx_u_(B,j)*S_(j,m)*dNdx_u_(H,m)*(i==v);
                            }
                        }
                    }
                }
            }
        }
    }
}

void IFDMI::ComputeFDBLMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                    mfem::ElementTransformation& Tr,
                                                    const mfem::Array<const mfem::Vector*>& elfun,
                                                    mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u,dim);
    dNdx_u_.SetSize(dof_u,dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    tmp1_.SetSize(dim*dim, dof_phi*dim*dim);
    dSdphi_.SetSize(dim*dim, dof_phi*dim*dim);
    elgradmat.SetSize(dof_u*dim, dof_phi*dim*dim);
    
    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute phi, displacement gradient, and deformation gradient
        Gradu_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
            }
        }

        dSdphi_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                I = k*dim+m;
                for (int v=0; v<dim; v++)
                {
                    for (int w=0; w<dim; w++)
                    {
                        for (int H=0; H<dof_phi; H++)
                        {
                            J = (v*dim+w)*dof_phi+H;
                            dSdphi_(I,J) += eta_*N_phi_[H]*((v==w) + Gradu_(v,w))*(k==m);
                            dSdphi_(I,J) += kappa_*N_phi_[H]*((k==v) + Gradu_(v,k))*(m==w);
                            dSdphi_(I,J) += nu_*N_phi_[H]*((m==v) + Gradu_(v,m))*(k==w);
                        }
                    }
                }
            }
        }
        
        // Push forward to the deformed configuration
        tmp1_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp1_((j*dim+i),vwH) += dSdphi_((j*dim+m),vwH)*F_(i,m);
                    }
                }
            }   
        }

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                I = i*dof_u+B;
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int j=0; j<dim; j++)
                    {
                        elgradmat(I,vwH) += dNdx_u_(B,j)*tmp1_((j*dim+i),vwH); // Transposed
                    }
                }
            }
        }
    }
}

void IFDMI::ComputeFDBAMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    dNdeta_phi_.SetSize(dof_phi, dim);
    dNdx_phi_.SetSize(dof_phi, dim);
    N_phi_.SetSize(dof_phi);
    phi_.SetSize(dim);
    Gradphi_.SetSize(dim, dim, dim);
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    S_.SetSize(dim);
    M_.SetSize(dim, dim, dim);
    dMdu_.SetSize(dim*dim*dim, dof_u*dim);
    dSdu_.SetSize(dim*dim, dof_u*dim);
    tmp1_.SetSize(dim*dim*dim, dof_u*dim);
    tmp2_.SetSize(dim*dim*dim, dof_u*dim);
    tmp3_.SetSize(dim);
    tmp4_.SetSize(dim*dim, dof_u*dim);
    tmp5_.SetSize(dim*dim, dof_u*dim);
    tmp6_.SetSize(dim);
    tmp7_.SetSize(dim, dim, dim);
    tmp8_.SetSize(dim, dim, dim);
    elgradmat.SetSize(dof_phi*dim*dim, dof_u*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Initialize element matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcDShape(int_point, dNdeta_phi_);
        mfem::Mult(dNdeta_phi_, Tr.InverseJacobian(), dNdx_phi_);
        el[1]->CalcShape(int_point, N_phi_);

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau1_ = material_->GetMatProp("tau1")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau2_ = material_->GetMatProp("tau2")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau3_ = material_->GetMatProp("tau3")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau4_ = material_->GetMatProp("tau4")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau5_ = material_->GetMatProp("tau5")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau6_ = material_->GetMatProp("tau6")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau7_ = material_->GetMatProp("tau7")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau8_ = material_->GetMatProp("tau8")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau9_ = material_->GetMatProp("tau9")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau10_ = material_->GetMatProp("tau10")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau11_ = material_->GetMatProp("tau11")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute the gradients and deformation tensors
        Gradu_ = 0.;
        phi_ = 0.;
        Gradphi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi_(i,j,k) += dNdx_phi_(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi_(i,j) = phi_(i,j) + static_cast<double>(i==j);
            }
        }

        // Compute M
        M_ = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        M_(m,n,p) += tau1_*(Gradphi_(m,q,q)*(n==p)+Gradphi_(q,q,n)*(m==p));
                        M_(m,n,p) += tau2_*(Gradphi_(q,m,q)*(n==p)+Gradphi_(q,q,p)*(m==n));
                        M_(m,n,p) += tau3_*Gradphi_(q,q,m)*(n==p);
                        M_(m,n,p) += tau4_*Gradphi_(n,q,q)*(m==p);
                        M_(m,n,p) += tau5_*(Gradphi_(q,n,q)*(m==p)+Gradphi_(p,q,q)*(m==n));
                        M_(m,n,p) += tau6_*Gradphi_(q,p,q)*(m==n);
                        
                        // q = r in formulation
                        M_(m,n,p) += tau7_*Gradu_(q,n)*Gradphi_(q,p,m);
                        M_(m,n,p) += tau8_*(Gradu_(q,p)*Gradphi_(q,m,n)+Gradu_(q,m)*Gradphi_(q,n,p));
                        M_(m,n,p) += tau9_*Gradu_(q,n)*Gradphi_(q,m,p);
                        M_(m,n,p) += tau10_*Gradu_(q,p)*Gradphi_(q,n,m);
                        M_(m,n,p) += tau11_*Gradu_(q,m)*Gradphi_(q,p,n);
                        
                        for (int r=0; r<dim; r++)
                        {
                            M_(m,n,p) += tau1_*(Gradu_(r,m)*Gradphi_(r,q,q)*(n==p)+Gradu_(r,q)*Gradphi_(r,q,n)*(m==p));
                            M_(m,n,p) += tau2_*(Gradu_(r,q)*Gradphi_(r,m,q)*(n==p)+Gradu_(r,q)*Gradphi_(r,q,p)*(m==n));
                            M_(m,n,p) += tau3_*Gradu_(r,q)*Gradphi_(r,q,m)*(n==p);
                            M_(m,n,p) += tau4_*Gradu_(r,n)*Gradphi_(r,q,q)*(m==p);
                            M_(m,n,p) += tau5_*(Gradu_(r,q)*Gradphi_(r,n,q)*(m==p)+Gradu_(r,p)*Gradphi_(r,q,q)*(m==n));
                            M_(m,n,p) += tau6_*Gradu_(r,q)*Gradphi_(r,p,q)*(m==n);
                        }
                    }
                    M_(m,n,p) += tau7_*Gradphi_(n,p,m);
                    M_(m,n,p) += tau8_*(Gradphi_(p,m,n)+Gradphi_(m,n,p));
                    M_(m,n,p) += tau9_*Gradphi_(n,m,p);
                    M_(m,n,p) += tau10_*Gradphi_(p,n,m);
                    M_(m,n,p) += tau11_*Gradphi_(m,p,n);
                }
            }   
        }

        // Compute SIGMA - S
        S_ = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(q,m) += sigma_*(Gradu_(q,m)+Gradu_(m,q));
                S_(q,m) += (nu_-sigma_)*(phi_(q,m)+Gradu_(m,q));
                S_(q,m) += (kappa_-sigma_)*(phi_(m,q)+Gradu_(q,m));

                for (int p=0; p<dim; p++)
                {
                    S_(q,m) += tau_*Gradu_(p,p)*(q==m);
                    S_(q,m) += sigma_*Gradu_(p,q)*Gradu_(p,m);
                    S_(q,m) += (eta_-tau_)*(phi_(p,p)+Gradu_(p,p))*(q==m);
                    S_(q,m) += (nu_-sigma_)*Gradu_(p,q)*phi_(p,m);
                    S_(q,m) += (kappa_-sigma_)*Gradu_(p,m)*phi_(p,q);

                    for (int r=0; r<dim; r++)
                    {
                        S_(q,m) += tau_*(Gradu_(r,p)*Gradu_(r,p)/2.)*(q==m);
                        S_(q,m) += (eta_-tau_)*phi_(r,p)*Gradu_(r,p)*(q==m);
                    }
                }
            }
        }

        dMdu_ = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    I = dim*dim*m+dim*n+p;
                    for (int v=0; v<dim; v++)
                    {
                        for (int H=0; H<dof_u; H++)
                        {
                            J = v*dof_u+H;
                            for (int q=0; q<dim; q++)
                            {
                                dMdu_(I,J) += tau1_*dNdx_u_(H,m)*Gradphi_(v,q,q)*(n==p);
                                dMdu_(I,J) += tau1_*dNdx_u_(H,q)*Gradphi_(v,q,n)*(m==p);
                                dMdu_(I,J) += tau2_*dNdx_u_(H,q)*Gradphi_(v,m,q)*(n==p);
                                dMdu_(I,J) += tau2_*dNdx_u_(H,q)*Gradphi_(v,q,p)*(m==n);
                                dMdu_(I,J) += tau3_*dNdx_u_(H,q)*Gradphi_(v,q,m)*(n==p);
                                dMdu_(I,J) += tau4_*dNdx_u_(H,n)*Gradphi_(v,q,q)*(m==p);
                                dMdu_(I,J) += tau5_*dNdx_u_(H,q)*Gradphi_(v,n,q)*(m==p);
                                dMdu_(I,J) += tau5_*dNdx_u_(H,p)*Gradphi_(v,q,q)*(m==n);
                                dMdu_(I,J) += tau6_*dNdx_u_(H,q)*Gradphi_(v,p,q)*(m==n);
                            }
                            dMdu_(I,J) += tau7_*dNdx_u_(H,n)*Gradphi_(v,p,m);
                            dMdu_(I,J) += tau8_*dNdx_u_(H,p)*Gradphi_(v,m,n);
                            dMdu_(I,J) += tau8_*dNdx_u_(H,m)*Gradphi_(v,n,p);
                            dMdu_(I,J) += tau9_*dNdx_u_(H,n)*Gradphi_(v,m,p);
                            dMdu_(I,J) += tau10_*dNdx_u_(H,p)*Gradphi_(v,n,m);
                            dMdu_(I,J) += tau11_*dNdx_u_(H,m)*Gradphi_(v,p,n);
                        }
                    }
                }
            }
        }

        dSdu_ = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                I = q*dim+m;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        dSdu_(I,J) += tau_*dNdx_u_(H,v)*(q==m);
                        dSdu_(I,J) += sigma_*(dNdx_u_(H,m)*(q==v) + dNdx_u_(H,q)*(m==v));
                        dSdu_(I,J) += sigma_*(dNdx_u_(H,q)*Gradu_(v,m) + Gradu_(v,q)*dNdx_u_(H,m));
                        dSdu_(I,J) += (eta_-tau_)*dNdx_u_(H,v)*(q==m);
                        dSdu_(I,J) += (nu_-sigma_)*(dNdx_u_(H,q)*(m==v) + dNdx_u_(H,q)*phi_(v,m));
                        dSdu_(I,J) += (kappa_-sigma_)*(dNdx_u_(H,m)*(q==v) + dNdx_u_(H,m)*phi_(v,q));

                        for (int p=0; p<dim; p++)
                        {
                            dSdu_(I,J) += tau_*dNdx_u_(H,p)*Gradu_(v,p)*(q==m);
                            dSdu_(I,J) += (eta_-tau_)*dNdx_u_(H,p)*phi_(v,p)*(q==m);
                        }
                    }
                }
            }
        }

        tmp7_ = 0.;
        for (int j=0; j<dim; j++)
        {
            for(int m=0; m<dim; m++)
            {
                for (int n=0; n<dim; n++)
                {
                    for (int p=0; p<dim; p++)
                    {
                        tmp7_(m,n,j) += M_(m,n,p)*chi_(j,p);
                    }
                }
            }
        }

        tmp8_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int j=0; j<dim; j++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        tmp8_(m,i,j) += F_(i,n)*tmp7_(m,n,j);
                    }
                }
            }
        }

        tmp1_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int vH=0; vH<(dim*dof_u); vH++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            tmp1_((dim*dim*k+dim*i+p),vH) += F_(i,n)*dMdu_((dim*dim*k+dim*n+p),vH);
                        }
                    }
                }
            }
        }
        tmp2_ = 0.;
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
                            tmp2_((dim*dim*k+dim*i+j),vH) += tmp1_((dim*dim*k+dim*i+p),vH)*chi_(j,p);
                        }
                    }
                }
            }
        }

        mfem::MultABt(S_, F_, tmp3_);

        tmp4_ = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        tmp4_((j*dim+m),vH) += F_(j,q)*dSdu_((q*dim+m),vH);
                    }
                }
            }
        }
        tmp5_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp5_((j*dim+i),vH) += tmp4_((j*dim+m),vH)*F_(i,m);
                    }
                }
            }
        }

        mfem::Mult(F_, S_, tmp6_);

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    I = (i*dim+j)*dof_phi+B;
                    for (int v=0; v<dim; v++)
                    {
                        for (int H=0; H<dof_u; H++)
                        {
                            J = v*dof_u+H;
                            for (int k=0; k<dim; k++)
                            {
                                for (int m=0; m<dim; m++)
                                {
                                    elgradmat(I,J) += dNdx_phi_(B,k)*(k==v)*dNdx_u_(H,m)*tmp8_(m,i,j);
                                }
                                elgradmat(I,J) += dNdx_phi_(B,k)*tmp2_((dim*dim*k+dim*i+j),(v*dof_u+H));
                                elgradmat(I,J) += N_phi_(B)*dNdx_u_(H,k)*(j==v)*tmp3_(k,i);
                                elgradmat(I,J) += N_phi_(B)*tmp6_(j,k)*dNdx_u_(H,k)*(i==v);
                            }
                            elgradmat(I,J) += N_phi_(B)*tmp5_((j*dim+i),(v*dof_u+H));
                        }
                    }
                }
            }
        }
    }
}

void IFDMI::ComputeFDBAMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                    mfem::ElementTransformation& Tr,
                                                    const mfem::Array<const mfem::Vector*>& elfun,
                                                    mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    dNdeta_phi_.SetSize(dof_phi, dim);
    dNdx_phi_.SetSize(dof_phi, dim);
    N_phi_.SetSize(dof_phi);
    phi_.SetSize(dim);
    Gradphi_.SetSize(dim, dim, dim);
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    S_.SetSize(dim);
    M_.SetSize(dim, dim, dim);
    dMdphi_.SetSize(dim*dim*dim, dof_phi*dim*dim);
    dSdphi_.SetSize(dim*dim, dof_phi*dim*dim);
    tmp1_.SetSize(dim*dim*dim, dof_phi*dim*dim);
    tmp2_.SetSize(dim*dim*dim, dof_phi*dim*dim);
    tmp3_.SetSize(dim*dim, dof_phi*dim*dim);
    tmp4_.SetSize(dim*dim, dof_phi*dim*dim);
    tmp7_.SetSize(dim, dim, dim);
    elgradmat.SetSize(dof_phi*dim*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Initialize element matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcDShape(int_point, dNdeta_phi_);
        mfem::Mult(dNdeta_phi_, Tr.InverseJacobian(), dNdx_phi_);
        el[1]->CalcShape(int_point, N_phi_);

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau1_ = material_->GetMatProp("tau1")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau2_ = material_->GetMatProp("tau2")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau3_ = material_->GetMatProp("tau3")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau4_ = material_->GetMatProp("tau4")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau5_ = material_->GetMatProp("tau5")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau6_ = material_->GetMatProp("tau6")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau7_ = material_->GetMatProp("tau7")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau8_ = material_->GetMatProp("tau8")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau9_ = material_->GetMatProp("tau9")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau10_ = material_->GetMatProp("tau10")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();
        tau11_ = material_->GetMatProp("tau11")->Eval(Tr,int_point) * int_point.weight * Tr.Weight();

        // Compute the gradients and deformation tensors
        Gradu_ = 0.;
        phi_ = 0.;
        Gradphi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi_(i,j,k) += dNdx_phi_(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi_(i,j) = phi_(i,j) + static_cast<double>(i==j);
            }
        }

        // Compute M
        M_ = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int q=0; q<dim; q++)
                    {
                        M_(m,n,p) += tau1_*(Gradphi_(m,q,q)*(n==p)+Gradphi_(q,q,n)*(m==p));
                        M_(m,n,p) += tau2_*(Gradphi_(q,m,q)*(n==p)+Gradphi_(q,q,p)*(m==n));
                        M_(m,n,p) += tau3_*Gradphi_(q,q,m)*(n==p);
                        M_(m,n,p) += tau4_*Gradphi_(n,q,q)*(m==p);
                        M_(m,n,p) += tau5_*(Gradphi_(q,n,q)*(m==p)+Gradphi_(p,q,q)*(m==n));
                        M_(m,n,p) += tau6_*Gradphi_(q,p,q)*(m==n);
                        
                        // q = r in formulation
                        M_(m,n,p) += tau7_*Gradu_(q,n)*Gradphi_(q,p,m);
                        M_(m,n,p) += tau8_*(Gradu_(q,p)*Gradphi_(q,m,n)+Gradu_(q,m)*Gradphi_(q,n,p));
                        M_(m,n,p) += tau9_*Gradu_(q,n)*Gradphi_(q,m,p);
                        M_(m,n,p) += tau10_*Gradu_(q,p)*Gradphi_(q,n,m);
                        M_(m,n,p) += tau11_*Gradu_(q,m)*Gradphi_(q,p,n);
                        
                        for (int r=0; r<dim; r++)
                        {
                            M_(m,n,p) += tau1_*(Gradu_(r,m)*Gradphi_(r,q,q)*(n==p)+Gradu_(r,q)*Gradphi_(r,q,n)*(m==p));
                            M_(m,n,p) += tau2_*(Gradu_(r,q)*Gradphi_(r,m,q)*(n==p)+Gradu_(r,q)*Gradphi_(r,q,p)*(m==n));
                            M_(m,n,p) += tau3_*Gradu_(r,q)*Gradphi_(r,q,m)*(n==p);
                            M_(m,n,p) += tau4_*Gradu_(r,n)*Gradphi_(r,q,q)*(m==p);
                            M_(m,n,p) += tau5_*(Gradu_(r,q)*Gradphi_(r,n,q)*(m==p)+Gradu_(r,p)*Gradphi_(r,q,q)*(m==n));
                            M_(m,n,p) += tau6_*Gradu_(r,q)*Gradphi_(r,p,q)*(m==n);
                        }
                    }
                    M_(m,n,p) += tau7_*Gradphi_(n,p,m);
                    M_(m,n,p) += tau8_*(Gradphi_(p,m,n)+Gradphi_(m,n,p));
                    M_(m,n,p) += tau9_*Gradphi_(n,m,p);
                    M_(m,n,p) += tau10_*Gradphi_(p,n,m);
                    M_(m,n,p) += tau11_*Gradphi_(m,p,n);
                }
            }   
        }

        dMdphi_ = 0.;
        for (int m=0; m<dim; m++)
        {
            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    I = dim*dim*m+dim*n+p; 
                    for (int v=0; v<dim; v++)
                    {
                        for (int w=0; w<dim; w++)
                        {
                            for (int H=0; H<dof_phi; H++)
                            {
                                J = (v*dim+w)*dof_phi+H;
                                dMdphi_(I,J) += tau1_*dNdx_phi_(H,w)*(m==v)*(n==p);
                                dMdphi_(I,J) += tau1_*Gradu_(v,m)*dNdx_phi_(H,w)*(n==p);
                                dMdphi_(I,J) += tau1_*dNdx_phi_(H,n)*(v==w)*(m==p);
                                dMdphi_(I,J) += tau1_*Gradu_(v,w)*dNdx_phi_(H,n)*(m==p);
                                dMdphi_(I,J) += tau2_*dNdx_phi_(H,v)*(m==w)*(n==p);
                                dMdphi_(I,J) += tau2_*dNdx_phi_(H,p)*(v==w)*(m==n);
                                dMdphi_(I,J) += tau2_*Gradu_(v,w)*dNdx_phi_(H,p)*(m==n);
                                dMdphi_(I,J) += tau3_*dNdx_phi_(H,m)*(v==w)*(n==p);
                                dMdphi_(I,J) += tau3_*Gradu_(v,w)*dNdx_phi_(H,m)*(n==p);
                                dMdphi_(I,J) += tau4_*dNdx_phi_(H,w)*(n==v)*(m==p);
                                dMdphi_(I,J) += tau4_*Gradu_(v,n)*dNdx_phi_(H,w)*(m==p);
                                dMdphi_(I,J) += tau5_*dNdx_phi_(H,v)*(n==w)*(m==p);
                                dMdphi_(I,J) += tau5_*dNdx_phi_(H,w)*(p==v)*(m==n);
                                dMdphi_(I,J) += tau5_*Gradu_(v,p)*dNdx_phi_(H,w)*(m==n);
                                dMdphi_(I,J) += tau6_*dNdx_phi_(H,v)*(p==w)*(m==n);
                                dMdphi_(I,J) += tau7_*dNdx_phi_(H,m)*(n==v)*(p==w);
                                dMdphi_(I,J) += tau7_*Gradu_(v,n)*dNdx_phi_(H,m)*(p==w);
                                dMdphi_(I,J) += tau8_*dNdx_phi_(H,n)*(p==v)*(m==w);
                                dMdphi_(I,J) += tau8_*Gradu_(v,p)*dNdx_phi_(H,n)*(m==w);
                                dMdphi_(I,J) += tau8_*dNdx_phi_(H,p)*(m==v)*(n==w);
                                dMdphi_(I,J) += tau8_*Gradu_(v,m)*dNdx_phi_(H,p)*(n==w);
                                dMdphi_(I,J) += tau9_*dNdx_phi_(H,p)*(n==v)*(m==w);
                                dMdphi_(I,J) += tau9_*Gradu_(v,n)*dNdx_phi_(H,p)*(m==w);
                                dMdphi_(I,J) += tau10_*dNdx_phi_(H,m)*(p==v)*(n==w);
                                dMdphi_(I,J) += tau10_*Gradu_(v,p)*dNdx_phi_(H,m)*(n==w);
                                dMdphi_(I,J) += tau11_*dNdx_phi_(H,n)*(m==v)*(p==w);
                                dMdphi_(I,J) += tau11_*Gradu_(v,m)*dNdx_phi_(H,n)*(p==w);

                                for (int q=0; q<dim; q++)
                                {   
                                    dMdphi_(I,J) += tau2_*Gradu_(v,q)*dNdx_phi_(H,q)*(m==w)*(n==p);
                                    dMdphi_(I,J) += tau5_*Gradu_(v,q)*dNdx_phi_(H,q)*(n==w)*(m==p);
                                    dMdphi_(I,J) += tau6_*Gradu_(v,q)*dNdx_phi_(H,q)*(p==w)*(m==n);
                                }
                            }
                        }
                    }
                }
            }
        }

        dSdphi_ = 0.;
        for (int q=0; q<dim; q++)
        {
            for (int m=0; m<dim; m++)
            {
                I = q*dim+m;
                for (int v=0; v<dim; v++)
                {
                    for (int w=0; w<dim; w++)
                    {
                        for (int H=0; H<dof_phi; H++)
                        {
                            J = (v*dim+w)*dof_phi+H;
                            dSdphi_(I,J) += (eta_-tau_)*N_phi_[H]*((v==w) + Gradu_(v,w))*(q==m);
                            dSdphi_(I,J) += (nu_-sigma_)*N_phi_[H]*((q==v) + Gradu_(v,q))*(m==w);
                            dSdphi_(I,J) += (kappa_-sigma_)*N_phi_[H]*((m==v) + Gradu_(v,m))*(q==w);
                        }
                    }
                }
            }
        }

        tmp1_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int k=0; k<dim; k++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                    {
                        for (int n=0; n<dim; n++)
                        {
                            tmp1_((dim*dim*k+dim*i+p),vwH) += F_(i,n)*dMdphi_((dim*dim*k+dim*n+p),vwH);
                        }
                    }
                }
            }
        }
        tmp2_ = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int k=0; k<dim; k++)
            {
                for (int i=0; i<dim; i++)
                { 
                    for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                    {
                        for (int p=0; p<dim; p++)
                        {
                            tmp2_((dim*dim*k+dim*i+j),vwH) += tmp1_((dim*dim*k+dim*i+p),vwH)*chi_(j,p);
                        }
                    }
                }
            }
        }

        tmp7_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int k=0; k<dim; k++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int n=0; n<dim; n++)
                    {
                        tmp7_(k,i,p) += F_(i,n)*M_(k,n,p);
                    }
                }
            }
        }

        tmp3_ = 0.;
        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int q=0; q<dim; q++)
                    {
                       tmp3_((j*dim+m),vwH) += F_(j,q)*dSdphi_((dim*q+m),vwH);
                    }
                }
            }
        }
        tmp4_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    for (int m=0; m<dim; m++)
                    {  
                        tmp4_((j*dim+i),vwH) += tmp3_((dim*j+m),vwH)*F_(i,m); 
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
                    I = (dim*i+j)*dof_phi+B;
                    for (int v=0; v<dim; v++)
                    {
                        for (int w=0; w<dim; w++)
                        {
                            for (int H=0; H<dof_phi; H++)
                            {
                                J = (dim*v+w)*dof_phi+H;
                                for (int k=0; k<dim; k++)
                                {
                                    elgradmat(I,J) += dNdx_phi_(B,k)*tmp2_((dim*dim*k+dim*i+j),((dim*v+w)*dof_phi+H));   
                                    elgradmat(I,J) += dNdx_phi_(B,k)*tmp7_(k,i,w)*N_phi_[H]*(j==v);
                                }
                                elgradmat(I,J) += N_phi_[B]*tmp4_((j*dim+i),((dim*v+w)*dof_phi+H));
                            }
                        }
                    }
                }
            }
        }
    }
}

void IFDMI::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec)
{
    ComputeFDBLMResidual(el, Tr, elfun, *elvec[0]);
    ComputeFDBAMResidual(el, Tr, elfun, *elvec[1]);
}

void IFDMI::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{
    ComputeFDBLMuGradient(el, Tr, elfun, *elmats(0,0));
    ComputeFDBLMphiGradient(el, Tr, elfun, *elmats(0,1));
    ComputeFDBAMuGradient(el, Tr, elfun, *elmats(1,0));
    ComputeFDBAMphiGradient(el, Tr, elfun, *elmats(1,1));
}

using FDMTI = FDMicromorphicTractionIntegrator;

void FDMTI::ComputeCauchyTractionResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            const mfem::Vector& u_fun, mfem::Vector& el_trac_vec)
{
    int I; // Aux index
    int dof_u = el.GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_u_.SetSize(dof_u);
    T_vec_.SetSize(dim);
    F_.SetSize(dim);
    el_trac_vec.SetSize(dof_u*dim);
    
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    el_trac_vec = 0.;
    if (T_ == nullptr) {return;} // return with null vector if T_ is not set

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcShape(int_point, N_u_);
        el.CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        
        // Compute nominal Cauchy traction vector
        T_->Eval(T_vec_, Tr, int_point);
        T_vec_ *= Tr.Weight() * int_point.weight;

        // Compute deformation gradient
        F_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    F_(i,j) += dNdx_u_(C,j)*u_fun[i*dof_u+C];
                }
                F_(i,j) += static_cast<double>(i==j);
            }
        }
 
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                I = i*dof_u+B;
                for (int m=0; m<dim; m++) // Push forward Cauchy traction vector
                {
                    el_trac_vec[I] -= N_u_[B]*F_(i,m)*T_vec_[m];
                }
            }
        }
    }
}

void FDMTI::ComputeDoubleTractionResidual(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            mfem::Vector& el_dub_trac_vec)
{
    int I; // Aux index
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);
    DT_vec_.SetSize(dim*dim);
    tmp1_.SetSize(dim*dim);
    tmp2_.SetSize(dim*dim);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    el_dub_trac_vec.SetSize(dof_phi*dim*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el[1]->GetGeomType(), 2*order);

    el_dub_trac_vec = 0.;
    if (DT_ == nullptr) {return;} // return with null vector if DT_ is not set

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);
        
        // Compute nominal double traction vector
        DT_->Eval(DT_vec_, Tr, int_point);
        DT_vec_ *= Tr.Weight() * int_point.weight;

        // Compute macro and micro deformation gradients
        F_ = 0.;
        chi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    F_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                for (int D=0; D<dof_phi; D++)
                {
                    chi_(i,j) += N_phi_[D]*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
                F_(i,j) += static_cast<double>(i==j);
                chi_(i,j) += static_cast<double>(i==j);
            }
        }

        // Push forward the double traction vector
        tmp1_ = 0.;
        for (int n=0; n<dim; n++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int p=0; p<dim; p++)
                {
                    tmp1_[dim*n+j] += chi_(j,p)*DT_vec_[dim*n+p];
                }
            }
        }

        tmp2_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int n=0; n<dim; n++)
                {
                    tmp2_[dim*i+j] += F_(i,n)*tmp1_[dim*n+j];
                }
            }
        }

        for(int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    I = (dim*i+j)*dof_phi+B;
                    el_dub_trac_vec[I] -= N_phi_[B]* tmp2_[dim*i+j];
                }
            }
        }
    }
}

void FDMTI::ComputeCauchyTractionuGradient(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux indices
    int dof_u = el.GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_u_.SetSize(dof_u);
    T_vec_.SetSize(dim);
    elgradmat.SetSize(dof_u*dim);
    
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    elgradmat = 0.;
    if (T_ == nullptr) {return;} // return with null matrix if T_ is not set

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcShape(int_point, N_u_);
        el.CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        
        // Compute traction vector
        T_->Eval(T_vec_, Tr, int_point);
        T_vec_ *= Tr.Weight() * int_point.weight;

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                I = i*dof_u+B;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        for (int m=0; m<dim; m++)
                        {
                            elgradmat(I,J) -= N_u_[B]*dNdx_u_(H,m)*(i==v)*T_vec_[m];
                        }
                    }
                }
            }
        }
    }
}

void FDMTI::ComputeCauchyTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elgradmat)
{
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();
    elgradmat.SetSize(dof_phi*dim*dim, dof_u*dim);
    elgradmat = 0.;
}

void FDMTI::ComputeDoubleTractionuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux indices
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);
    DT_vec_.SetSize(dim*dim);
    tmp1_.SetSize(dim*dim);
    chi_.SetSize(dim);
    elgradmat.SetSize(dof_u*dim, dof_phi*dim*dim);
    
    elgradmat = 0.;
    if (DT_ == nullptr) {return;} // return with null matrix if DT_ is not set

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el[1]->GetGeomType(), 2*order);

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);
        
        // Compute nominal double traction vector
        DT_->Eval(DT_vec_, Tr, int_point);
        DT_vec_ *= Tr.Weight() * int_point.weight;

        // Compute macro and micro deformation gradients
        F_ = 0.;
        chi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    F_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                for (int D=0; D<dof_phi; D++)
                {
                    chi_(i,j) += N_phi_[D]*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
                F_(i,j) += static_cast<double>(i==j);
                chi_(i,j) += static_cast<double>(i==j);
            }
        }

        // Push forward the double traction vector
        tmp1_ = 0.;
        for (int n=0; n<dim; n++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int p=0; p<dim; p++)
                {
                    tmp1_[dim*n+j] += chi_(j,p)*DT_vec_[dim*n+p];
                }
            }
        }

        for(int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    I = (dim*i+j)*dof_phi+B;
                    for (int v=0; v<dim; v++)
                    {
                        for (int H=0; H<dof_u; H++)
                        {
                            J = v*dof_u+H;
                            for (int n=0; n<dim; n++)
                            {
                                elgradmat(I,J) -= N_phi_[B]*dNdx_u_(H,n)*(i==v)*tmp1_[dim*n+j];
                            }
                        }
                    }
                }
            }
        }
    }
}

void FDMTI::ComputeDoubleTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                mfem::DenseMatrix& elgradmat)
{
    int I, J; 
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);
    DT_vec_.SetSize(dim*dim);
    tmp1_.SetSize(dim*dim);
    F_.SetSize(dim);
    elgradmat.SetSize(dof_phi*dim*dim);
    
    elgradmat = 0.;
    if (DT_ == nullptr) {return;} // return with null matrix if DT_ is not set

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el[1]->GetGeomType(), 2*order);

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);
        
        // Compute nominal double traction vector
        DT_->Eval(DT_vec_, Tr, int_point);
        DT_vec_ *= Tr.Weight() * int_point.weight;

        // Compute macro and micro deformation gradients
        F_ = 0.;
        chi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    F_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                for (int D=0; D<dof_phi; D++)
                {
                    chi_(i,j) += N_phi_[D]*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
                F_(i,j) += static_cast<double>(i==j);
                chi_(i,j) += static_cast<double>(i==j);
            }
        }

        // Push forward the double traction vector
        tmp1_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int p=0; p<dim; p++)
            {
                for (int n=0; n<dim; n++)
                {
                    tmp1_[dim*i+p] += F_(i,n)*DT_vec_[dim*n+p];
                }
            }
        }

        for(int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof_phi; B++)
                {
                    I = (dim*i+j)*dof_phi+B;
                    for (int v=0; v<dim; v++)
                    {
                        for (int w=0; w<dim; w++)
                        {
                            for (int H=0; H<dof_phi; H++)
                            {
                                J = (dim*v+w)*dof_phi+H;
                                elgradmat(I,J) -= N_phi_[B]*N_phi_[H]*(j==v)*tmp1_[dim*i+w];
                            }
                        }
                    }
                }
            }
        }
    }
}

FDMTI::FDMicromorphicTractionIntegrator()
{
    T_ = nullptr;
    DT_ = nullptr;
    owns_T_ = false;
    owns_DT_ = false;
}

void FDMTI::SetTractionCoefficient(mfem::VectorCoefficient* T, const int space, const bool owns_T)
{
    if (space == 0)
    {
        if ((T_ != nullptr) && owns_T) {delete T_;}
        T_ = T;
        owns_T_ = owns_T;
    }
    else if (space == 1)
    {
        if ((DT_ != nullptr) && owns_T) {delete DT_;}
        DT_ = T;
        owns_DT_ = owns_T;
    }
    else {MFEM_ABORT("Traction space must be 0 or 1.");}
}

void FDMTI::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec)
{
    ComputeCauchyTractionResidual(*el[0], Tr, *elfun[0], *elvec[0]);
    ComputeDoubleTractionResidual(el, Tr, elfun, *elvec[1]);
}

void FDMTI::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{ 
    ComputeCauchyTractionuGradient(*el[0], Tr, *elmats(0,0));
    ComputeCauchyTractionphiGradient(el, Tr, *elmats(0,1));
    ComputeDoubleTractionuGradient(el, Tr, elfun, *elmats(1,0));
    ComputeDoubleTractionphiGradient(el, Tr, elfun, *elmats(1,1));
}

FDMTI::~FDMicromorphicTractionIntegrator()
{
    if (owns_T_) {delete T_;}
    if (owns_DT_) {delete DT_;}
}

using FFDMI = FungFDMicromorphicIntegrator;

int FFDMI::MapVoigt(const int i, const int j)
{
    if ((i == 1 && j == 2) || (i == 2 && j == 1)) {return 3;} // 23
    if ((i == 0 && j == 2) || (i == 2 && j == 0)) {return 4;} // 13
    if ((i == 0 && j == 1) || (i == 1 && j == 0)) {return 5;} // 12
    return i; // for 11, 22, and 33
}

void FFDMI::ComputeE()
{   
    tmp2_.SetSize(Gradu_.Height());
    mfem::MultAtB(Gradu_, Gradu_, tmp2_);
    for (int i=0; i<Gradu_.Height(); i++)
    {
        for (int j=0; j<Gradu_.Width(); j++)
        {
            E_(i,j) = (Gradu_(i,j) + Gradu_(j,i) + tmp2_(i,j))/2.;
        }
    }
}

void FFDMI::ComputeLambda()
{   
    Lambda_ = 0.;
    if (material_->GetMaterialDescription() == MaterialDescription::FungEringen2D)
    {
        Lambda_ += A1_*std::pow(E_(0,0), 2);
        Lambda_ += A2_*std::pow(E_(1,1), 2);
        Lambda_ += 2.*A3_*E_(0,0)*E_(1,1);
        Lambda_ += A4_*std::pow(E_(0,1), 2);
        Lambda_ += 2.*A5_*E_(0,1)*E_(0,0);
        Lambda_ += 2.*A6_*E_(0,1)*E_(1,1);
    }
    else if (material_->GetMaterialDescription() == MaterialDescription::FungEringen3D)
    {
        Lambda_ += A1_*std::pow(E_(0,0), 2);
        Lambda_ += A2_*std::pow(E_(1,1), 2);
        Lambda_ += 2.*A3_*E_(0,0)*E_(1,1);
        Lambda_ += A4_*std::pow(E_(0,1), 2);
        Lambda_ += 2.*A5_*E_(0,1)*E_(0,0);
        Lambda_ += 2.*A6_*E_(0,1)*E_(1,1);
        Lambda_ += 2.*A7_*E_(0,1)*E_(2,2);
        Lambda_ += 2.*A8_*E_(0,1)*E_(1,2);
        Lambda_ += 2.*A9_*E_(0,1)*E_(0,2);
        Lambda_ += A10_*std::pow(E_(2,2), 2);
        Lambda_ += 2.*A11_*E_(0,0)*E_(2,2);
        Lambda_ += 2.*A12_*E_(1,1)*E_(2,2);
        Lambda_ += A13_*std::pow(E_(0,2), 2);
        Lambda_ += 2.*A14_*E_(0,2)*E_(0,0);
        Lambda_ += 2.*A15_*E_(0,2)*E_(1,1);
        Lambda_ += 2.*A16_*E_(0,2)*E_(2,2);
        Lambda_ += 2.*A17_*E_(0,2)*E_(1,2);
        Lambda_ += A18_*std::pow(E_(1,2), 2);
        Lambda_ += 2.*A19_*E_(1,2)*E_(0,0);
        Lambda_ += 2.*A20_*E_(1,2)*E_(1,1);
        Lambda_ += 2.*A21_*E_(1,2)*E_(2,2);
    }
    else{MFEM_ABORT("Invalid material description encountered.");}
}
      
void FFDMI::ComputedLambdadE()
{
    if (material_->GetMaterialDescription() == MaterialDescription::FungEringen2D)
    {
        dLambdadE_(0,0) = A1_*E_(0,0) + A3_*E_(1,1) + A5_*E_(0,1);
        dLambdadE_(0,1) = A4_*E_(0,1) + A5_*E_(0,0) + A6_*E_(1,1);
        dLambdadE_(1,0) = dLambdadE_(0,1); 
        dLambdadE_(1,1) = A2_*E_(1,1) + A3_*E_(0,0) + A6_*E_(0,1);
    }
    else if (material_->GetMaterialDescription() == MaterialDescription::FungEringen3D)
    {
        dLambdadE_(0,0) = A1_*E_(0,0) + A3_*E_(1,1) + A5_*E_(0,1) + A11_*E_(2,2) + A14_*E_(0,2) + A19_*E_(1,2);
        dLambdadE_(0,1) = A4_*E_(0,1) + A5_*E_(0,0) + A6_*E_(1,1) + A7_*E_(2,2) + A8_*E_(1,2) + A9_*E_(0,2);
        dLambdadE_(0,2) = A9_*E_(0,1) + A13_*E_(0,2) + A14_*E_(0,0) + A15_*E_(1,1) + A16_*E_(2,2) + A17_*E_(1,2);
        dLambdadE_(1,0) = dLambdadE_(0,1); 
        dLambdadE_(1,1) = A2_*E_(1,1) + A3_*E_(0,0) + A6_*E_(0,1) + A12_*E_(2,2) + A15_*E_(0,2) + A20_*E_(1,2);
        dLambdadE_(1,2) = A8_*E_(0,1) + A17_*E_(0,2) + A18_*E_(1,2) + A19_*E_(0,0) + A20_*E_(1,1) + A21_*E_(2,2);
        dLambdadE_(2,0) = dLambdadE_(0,2);
        dLambdadE_(2,1) = dLambdadE_(1,2);
        dLambdadE_(2,2) = A7_*E_(0,1) + A10_*E_(2,2) + A11_*E_(0,0) + A12_*E_(1,1) + A16_*E_(0,2) + A12_*E_(2,3);
    }
    else{MFEM_ABORT("Invalid material description encountered.");}
    dLambdadE_ *= 2.; // Due to product rule and symmetry
}

void FFDMI::ComputeA()
{
    const int dim = Gradu_.Height();
    
    int idx_kl, idx_mn;

    A_ = 0.;
    for (int k=0; k<dim; k++)
    {
        for (int l=0; l<dim; l++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int n=0; n<dim; n++)
                {
                    idx_kl = dim*k+l; 
                    idx_mn = dim*m+n;

                    if (k == 0 && l == 0 && m == 0 && n == 0)
                    {
                        A_(idx_kl, idx_mn) += A1_;
                    }
                    else if (k == 1 && l == 1 && m == 1 && n == 1)
                    {
                        A_(idx_kl, idx_mn) += A2_;
                    }
                    else if (k == 0 && l == 0 && m == 1 && n == 1)
                    {
                        A_(idx_kl, idx_mn) += A3_;
                        A_(idx_mn, idx_kl) += A3_;
                    }
                    else if (k == 0 && l == 1 && m == 0 && n == 1)
                    {
                        A_(idx_kl, idx_mn) += A4_;
                    }
                    else if (k == 0 && l == 1 && m == 0 && n == 0)
                    {
                        A_(idx_kl, idx_mn) += A5_;
                        A_(idx_mn, idx_kl) += A5_;
                    }
                    else if (k == 0 && l == 1 && m == 1 && n == 1)
                    {
                        A_(idx_kl, idx_mn) += A6_;
                        A_(idx_mn, idx_kl) += A6_;
                    }
                    /*
                    else if (k == 0 && l == 1 && m == 2 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A7_;
                        A_(idx_mn, idx_kl) += A7_;
                    }
                    else if (k == 0 && l == 1 && m == 1 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A8_;
                        A_(idx_mn, idx_kl) += A8_;
                    }
                    else if (k == 0 && l == 1 && m == 0 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A9_;
                        A_(idx_mn, idx_kl) += A9_;
                    }
                    else if (k == 2 && l == 2 && m == 2 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A10_;
                    }
                    else if (k == 2 && l == 2 && m == 2 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A10_;
                        A_(idx_mn, idx_kl) += A10_;
                    }
                    else if (k == 0 && l == 0 && m == 2 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A11_;
                        A_(idx_mn, idx_kl) += A11_;
                    }
                    else if (k == 1 && l == 1 && m == 2 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A12_;
                        A_(idx_mn, idx_kl) += A12_;
                    }
                    else if (k == 0 && l == 2 && m == 0 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A13_;
                    }
                    else if (k == 0 && l == 2 && m == 0 && n == 0)
                    {
                        A_(idx_kl, idx_mn) += A14_;
                        A_(idx_mn, idx_kl) += A14_;
                    }
                    else if (k == 0 && l == 2 && m == 1 && n == 1)
                    {
                        A_(idx_kl, idx_mn) += A15_;
                        A_(idx_mn, idx_kl) += A15_;
                    }
                    else if (k == 0 && l == 2 && m == 2 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A16_;
                        A_(idx_mn, idx_kl) += A16_;
                    }
                    else if (k == 0 && l == 2 && m == 1 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A17_;
                        A_(idx_mn, idx_kl) += A17_;
                    }
                    else if (k == 1 && l == 2 && m == 1 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A18_;
                    }
                    else if (k == 1 && l == 2 && m == 0 && n == 0)
                    {
                        A_(idx_kl, idx_mn) += A19_;
                        A_(idx_mn, idx_kl) += A19_;
                    }
                    else if (k == 1 && l == 2 && m == 1 && n == 1)
                    {
                        A_(idx_kl, idx_mn) += A20_;
                        A_(idx_mn, idx_kl) += A20_;
                    }
                    else if (k == 1 && l == 2 && m == 2 && n == 2)
                    {
                        A_(idx_kl, idx_mn) += A21_;
                        A_(idx_mn, idx_kl) += A21_;
                    }
                    */
                }
            }
        }
    }
}

void FFDMI::ComputeFungFDBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                        mfem::ElementTransformation& Tr, 
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::Vector& elresvec)
{
    int I; // Aux. index;
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    phi_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    tmp1_.SetSize(dim);
    dLambdadE_.SetSize(dim);
    E_.SetSize(dim);
    elresvec.SetSize(dof_u*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elresvec = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        a_ = material_->GetMatProp("a")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A6_ = material_->GetMatProp("A6")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        if (material_->GetMaterialDescription() == MaterialDescription::FungEringen3D)
        {
            A7_ = material_->GetMatProp("A7")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A8_ = material_->GetMatProp("A8")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A9_ = material_->GetMatProp("A9")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A10_ = material_->GetMatProp("A10")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A11_ = material_->GetMatProp("A11")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A12_ = material_->GetMatProp("A12")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A13_ = material_->GetMatProp("A13")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A14_ = material_->GetMatProp("A14")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A15_ = material_->GetMatProp("A15")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A16_ = material_->GetMatProp("A16")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A17_ = material_->GetMatProp("A17")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A18_ = material_->GetMatProp("A18")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A19_ = material_->GetMatProp("A19")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A20_ = material_->GetMatProp("A20")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A21_ = material_->GetMatProp("A21")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        }

        // Compute phi, displacement gradient, and deformation gradient
        Gradu_ = 0.;
        phi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
            }
        }

        ComputeE(); // Green-Lagrange strain stored in E_
        ComputeLambda(); // Exponential energy
        ComputedLambdadE(); // Exponential energy derivative stored in dLambdadE_

        // Compute stress measure S
        S_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += (a_/2.)*dLambdadE_(k,m)*std::exp(Lambda_);
                S_(k,m) += sigma_*(Gradu_(k,m)+Gradu_(m,k));
                S_(k,m) += kappa_*(phi_(k,m)+Gradu_(m,k));
                S_(k,m) += nu_*(phi_(m,k)+Gradu_(k,m));

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) += tau_*Gradu_(p,p)*(k==m);
                    S_(k,m) += sigma_*Gradu_(p,k)*Gradu_(p,m);
                    S_(k,m) += kappa_*Gradu_(p,k)*phi_(p,m);
                    S_(k,m) += nu_*Gradu_(p,m)*phi_(p,k);
                    S_(k,m) += eta_*(phi_(p,p)+Gradu_(p,p))*(k==m);

                    for (int r=0; r<dim; r++)
                    {
                        S_(k,m) += tau_*(Gradu_(r,p)*Gradu_(r,p)/2.)*(k==m);
                        S_(k,m) += eta_*phi_(r,p)*Gradu_(r,p)*(k==m);
                    }
                }
            }
        }

        // Transform S
        mfem::MultABt(S_, F_, tmp1_);

        // Compute the residual vector
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                I = i*dof_u+B;
                for (int j=0; j<dim; j++)
                {
                    elresvec[I] += dNdx_u_(B,j)*tmp1_(j,i); // Transposed
                }
            }
        }
    }
}

void FFDMI::ComputeFungFDBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::DenseMatrix& elgradmat)
{
    int I, J, K; // Aux. indices
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    phi_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    dSdu_.SetSize(dim*dim, dof_u*dim);
    tmp1_.SetSize(dim*dim, dof_u*dim);
    E_.SetSize(dim);
    dLambdadE_.SetSize(dim);
    A_.SetSize(dim*dim);
    elgradmat.SetSize(dof_u*dim, dof_u*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        a_ = material_->GetMatProp("a")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        A6_ = material_->GetMatProp("A6")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        if (material_->GetMaterialDescription() == MaterialDescription::FungEringen3D)
        {
            A7_ = material_->GetMatProp("A7")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A8_ = material_->GetMatProp("A8")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A9_ = material_->GetMatProp("A9")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A10_ = material_->GetMatProp("A10")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A11_ = material_->GetMatProp("A11")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A12_ = material_->GetMatProp("A12")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A13_ = material_->GetMatProp("A13")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A14_ = material_->GetMatProp("A14")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A15_ = material_->GetMatProp("A15")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A16_ = material_->GetMatProp("A16")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A17_ = material_->GetMatProp("A17")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A18_ = material_->GetMatProp("A18")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A19_ = material_->GetMatProp("A19")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A20_ = material_->GetMatProp("A20")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A21_ = material_->GetMatProp("A21")->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        }

        // Compute phi, displacement gradient, and deformation gradient
        Gradu_ = 0.;
        phi_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
            }
        }

        ComputeE(); // Green-Lagrange strain stored in E_
        ComputeLambda(); // Exponential energy
        ComputedLambdadE(); // Exponential energy derivative stored in dLambdadE_
        ComputeA(); // Material tensor A_{klmn} stored in A_

        // Compute stress measure S and its derivatives dSdu
        S_ = 0.;
        dSdu_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += (a_/2.)*dLambdadE_(k,m)*std::exp(Lambda_);
                S_(k,m) += sigma_*(Gradu_(k,m)+Gradu_(m,k));
                S_(k,m) += kappa_*(phi_(k,m)+Gradu_(m,k));
                S_(k,m) += nu_*(phi_(m,k)+Gradu_(k,m));

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) += tau_*Gradu_(p,p)*(k==m);
                    S_(k,m) += sigma_*Gradu_(p,k)*Gradu_(p,m);
                    S_(k,m) += kappa_*Gradu_(p,k)*phi_(p,m);
                    S_(k,m) += nu_*Gradu_(p,m)*phi_(p,k);
                    S_(k,m) += eta_*(phi_(p,p)+Gradu_(p,p))*(k==m);

                    for (int r=0; r<dim; r++)
                    {
                        S_(k,m) += tau_*(Gradu_(r,p)*Gradu_(r,p)/2.)*(k==m);
                        S_(k,m) += eta_*phi_(r,p)*Gradu_(r,p)*(k==m);
                    }
                }

                I = k*dim+m;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        for (int n=0; n<dim; n++)
                        {
                            for (int p=0; p<dim; p++)
                            {
                                K = n*dim + p;
                                dSdu_(I,J) += a_*A_(I,K)*(dNdx_u_(H,p)*(n==v)/2.)*std::exp(Lambda_);
                                dSdu_(I,J) += a_*A_(I,K)*(dNdx_u_(H,n)*(p==v)/2.)*std::exp(Lambda_);
                                dSdu_(I,J) += a_*A_(I,K)*(dNdx_u_(H,n)*Gradu_(v,p)/2.)*std::exp(Lambda_);
                                dSdu_(I,J) += a_*A_(I,K)*(dNdx_u_(H,p)*Gradu_(v,n)/2.)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/2.)*dLambdadE_(k,m)*dLambdadE_(n,p)*(dNdx_u_(H,p)*(n==v)/2.)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/2.)*dLambdadE_(k,m)*dLambdadE_(n,p)*(dNdx_u_(H,n)*(p==v)/2.)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/2.)*dLambdadE_(k,m)*dLambdadE_(n,p)*(dNdx_u_(H,n)*Gradu_(v,p)/2.)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/2.)*dLambdadE_(k,m)*dLambdadE_(n,p)*(dNdx_u_(H,p)*Gradu_(v,n)/2.)*std::exp(Lambda_);
                            }
                        }

                        dSdu_(I,J) += tau_*dNdx_u_(H,v)*(k==m);
                        dSdu_(I,J) += sigma_*(dNdx_u_(H,m)*(k==v) + dNdx_u_(H,k)*(m==v));
                        dSdu_(I,J) += sigma_*(dNdx_u_(H,k)*Gradu_(v,m) + dNdx_u_(H,m)*Gradu_(v,k));
                        dSdu_(I,J) += eta_*dNdx_u_(H,v)*(k==m);
                        dSdu_(I,J) += kappa_*(dNdx_u_(H,k)*(m==v) + dNdx_u_(H,k)*phi_(v,m));
                        dSdu_(I,J) += nu_*(dNdx_u_(H,m)*(k==v) + dNdx_u_(H,m)*phi_(v,k));

                        for (int p=0; p<dim; p++)
                        {
                            dSdu_(I,J) += tau_*dNdx_u_(H,p)*Gradu_(v,p)*(k==m);
                            dSdu_(I,J) += eta_*dNdx_u_(H,p)*phi_(v,p)*(k==m);
                        }
                    }
                }
            }
        }
        
        tmp1_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    for (int m=0; m<dim; m++)
                    {
                        tmp1_((j*dim+i),vH) += dSdu_((j*dim+m),vH)*F_(i,m);
                    }
                }
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof_u; B++)
            {
                I = i*dof_u+B;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        for (int j=0; j<dim; j++)
                        {
                            // Note that both tmp1 and S are transposed
                            elgradmat(I,J) += dNdx_u_(B,j)*tmp1_((j*dim+i),(v*dof_u+H));
                            for (int m=0; m<dim; m++)
                            {
                                elgradmat(I,J) += dNdx_u_(B,j)*S_(j,m)*dNdx_u_(H,m)*(i==v);
                            }
                        }
                    }
                }
            }
        }
    }
}

void FFDMI::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                            mfem::ElementTransformation& Tr, 
                            const mfem::Array<const mfem::Vector*>& elfun,
                            const mfem::Array<mfem::Vector*>& elvec)
{
    ComputeFungFDBLMResidual(el, Tr, elfun, *elvec[0]);
    ComputeFDBAMResidual(el, Tr, elfun, *elvec[1]);
}

void FFDMI::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{
    ComputeFungFDBLMuGradient(el, Tr, elfun, *elmats(0,0));
    ComputeFDBLMphiGradient(el, Tr, elfun, *elmats(0,1));
    ComputeFDBAMuGradient(el, Tr, elfun, *elmats(1,0));
    ComputeFDBAMphiGradient(el, Tr, elfun, *elmats(1,1));
}
