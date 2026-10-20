#include "MicromorphicIntegrators.hpp"

using MILI = MicromorphicIsotropicLinearIntegrator;

template<LinearFormulation form>
void MILI::AssembleTopLeftElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                        mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    const int dof = el.GetDof();
    const int dim = el.GetDim();
    double weight;
    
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

        weight = Tr.Weight()*int_point.weight;

        if constexpr (form == LinearFormulation::Mindlin)
        {
            lambda_ = material_->GetMatProp("lambda")->Eval(Tr, int_point);
            mu_ = material_->GetMatProp("mu")->Eval(Tr, int_point);
            b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point);
            b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point);
            b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point);
            g1_ = material_->GetMatProp("g1")->Eval(Tr, int_point);
            g2_ = material_->GetMatProp("g2")->Eval(Tr, int_point);
        }
        else if constexpr (form == LinearFormulation::Eringen)
        {
            lambda_ = material_->GetMatProp("lambda")->Eval(Tr, int_point);
            mu_ = material_->GetMatProp("mu")->Eval(Tr, int_point);
            eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point);
            nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point);
            kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point);
            tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point);
            sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point);
        }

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
                            if constexpr (form == LinearFormulation::Mindlin)
                            {
                                elmat(I,J) += dNdx_(B,j)*dNdx_(A,j)*(i==m)*(mu_+b2_+2.*g2_)*weight;
                                elmat(I,J) += dNdx_(B,j)*dNdx_(A,i)*(j==m)*(mu_+b3_+2.*g2_)*weight;
                                elmat(I,J) += dNdx_(B,j)*dNdx_(A,m)*(i==j)*(lambda_+b1_+2.*g1_)*weight;
                            }
                            else if constexpr (form == LinearFormulation::Eringen)
                            {
                                elmat(I,J) += dNdx_(B,j)*dNdx_(A,j)*(i==m)*(mu_+sigma_+kappa_)*weight;
                                elmat(I,J) += dNdx_(B,j)*dNdx_(A,i)*(j==m)*(mu_+sigma_+nu_)*weight;
                                elmat(I,J) += dNdx_(B,j)*dNdx_(A,m)*(i==j)*(lambda_+tau_+eta_)*weight;
                            }
                        }
                    }
                }
            }
        }
    }
}

template<LinearFormulation form>
void MILI::AssembleBottomRightElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    const int dof = el.GetDof();
    const int dim = el.GetDim();
    double weight;
    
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

        weight = int_point.weight*Tr.Weight();

        if constexpr (form == LinearFormulation::Mindlin)
        {
            b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point);
            b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point);
            b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point);
            A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point);
            A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point);
            A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point);
            A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point);
            A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point);
            A8_ = material_->GetMatProp("A8")->Eval(Tr, int_point);
            A10_ = material_->GetMatProp("A10")->Eval(Tr, int_point);
            A11_ = material_->GetMatProp("A11")->Eval(Tr, int_point);
            A13_ = material_->GetMatProp("A13")->Eval(Tr, int_point);
            A14_ = material_->GetMatProp("A14")->Eval(Tr, int_point);
            A15_ = material_->GetMatProp("A15")->Eval(Tr, int_point);
        }
        else if constexpr (form == LinearFormulation::Eringen)
        {
            eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point);
            nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point);
            kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point);
            tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point);
            sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point);
            tau1_ = material_->GetMatProp("tau1")->Eval(Tr, int_point);
            tau2_ = material_->GetMatProp("tau2")->Eval(Tr, int_point);
            tau3_ = material_->GetMatProp("tau3")->Eval(Tr, int_point);
            tau4_ = material_->GetMatProp("tau4")->Eval(Tr, int_point);
            tau5_ = material_->GetMatProp("tau5")->Eval(Tr, int_point);
            tau6_ = material_->GetMatProp("tau6")->Eval(Tr, int_point);
            tau7_ = material_->GetMatProp("tau7")->Eval(Tr, int_point);
            tau8_ = material_->GetMatProp("tau8")->Eval(Tr, int_point);
            tau9_ = material_->GetMatProp("tau9")->Eval(Tr, int_point);
            tau10_ = material_->GetMatProp("tau10")->Eval(Tr, int_point);
            tau11_ = material_->GetMatProp("tau11")->Eval(Tr, int_point);
        }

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
                                if constexpr (form == LinearFormulation::Mindlin)
                                {
                                    for (int k=0; k<dim; k++)
                                    {
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(k==m)*(i==j)*A1_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(m==n)*(j==k)*A1_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(m==n)*(i==k)*A2_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(k==n)*(i==j)*A2_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(m==n)*(i==j)*A3_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(i==m)*(j==k)*A4_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(i==n)*(j==k)*A5_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(j==m)*(i==k)*A5_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(j==n)*(i==k)*A8_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(i==m)*(j==n)*A10_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(j==m)*(k==n)*A11_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(k==m)*(i==n)*A11_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(i==m)*(k==n)*A13_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(j==m)*(i==n)*A14_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(k==m)*(j==n)*A15_*weight;
                                    }
                                    elmat(I,J) += N_(B)*N_(A)*(i==m)*(j==n)*b2_*weight;
                                    elmat(I,J) += N_(B)*N_(A)*(j==m)*(i==n)*b3_*weight;
                                    elmat(I,J) += N_(B)*N_(A)*(m==n)*(i==j)*b1_*weight;
                                }
                                else if constexpr (form == LinearFormulation::Eringen)
                                {
                                    for (int k=0; k<dim; k++)
                                    {
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(k==m)*(i==j)*tau1_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(m==n)*(j==k)*tau1_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(k==n)*(i==j)*tau2_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(m==n)*(i==k)*tau2_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(m==n)*(i==j)*tau3_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(i==m)*(k==j)*tau4_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(i==n)*(j==k)*tau5_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,n)*(j==m)*(i==k)*tau5_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,m)*(j==n)*(i==k)*tau6_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(i==m)*(j==n)*tau7_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(j==m)*(k==n)*tau8_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(k==m)*(i==n)*tau8_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,j)*(i==m)*(k==n)*tau9_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,k)*(j==m)*(i==n)*tau10_*weight;
                                        elmat(I,J) += dNdx_(B,k)*dNdx_(A,i)*(k==m)*(j==n)*tau11_*weight;
                                    }
                                    elmat(I,J) += N_(B)*N_(A)*(i==m)*(j==n)*(kappa_-sigma_)*weight;
                                    elmat(I,J) += N_(B)*N_(A)*(j==m)*(i==n)*(nu_-sigma_)*weight;
                                    elmat(I,J) += N_(B)*N_(A)*(m==n)*(i==j)*(eta_-tau_)*weight;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

void MILI::AssembleElementMatrix(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                mfem::DenseMatrix& elmat)
{
    switch (block_)
    {
        case Block::TopLeft:
            switch (form_)
            {
                case LinearFormulation::Mindlin:
                    AssembleTopLeftElementMatrix<LinearFormulation::Mindlin>(el, Tr, elmat);
                    break;

                case LinearFormulation::Eringen:
                    AssembleTopLeftElementMatrix<LinearFormulation::Eringen>(el, Tr, elmat);
                    break;

                default:
                    MFEM_ABORT("Invalid LinearFormulation.");
            };
            break;

        case Block::BottomRight:
            switch (form_)
            {
                case LinearFormulation::Mindlin:
                    AssembleBottomRightElementMatrix<LinearFormulation::Mindlin>(el, Tr, elmat);
                    break;

                case LinearFormulation::Eringen:
                    AssembleBottomRightElementMatrix<LinearFormulation::Eringen>(el, Tr, elmat);
                    break;

                default:
                    MFEM_ABORT("Invalid LinearFormulation.");
            };
            break;

        default:
            MFEM_ABORT("Expected Block::TopLeft or Block::BottomRight for BilinearForm assembly.");
    }
}

template<LinearFormulation form>
void MILI::AssembleTopRightElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                            mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    const int trial_dof = trial_fe.GetDof();
    const int test_dof = test_fe.GetDof();
    const int dim = trial_fe.GetDim();
    double weight;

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
        test_fe.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        trial_fe.CalcShape(int_point, N_);

        weight = int_point.weight*Tr.Weight();

        if constexpr (form == LinearFormulation::Mindlin)
        {
            b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point);
            b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point);
            b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point);
            g1_ = material_->GetMatProp("g1")->Eval(Tr, int_point);
            g2_ = material_->GetMatProp("g2")->Eval(Tr, int_point);
        }
        else if constexpr (form == LinearFormulation::Eringen)
        {
            eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point);
            nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point);
            kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point);
        }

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
                                if constexpr (form == LinearFormulation::Mindlin)
                                {
                                    elmat(I,J) -= dNdx_(B,j)*N_(A)*(i==m)*(j==n)*(b2_+g2_)*weight;
                                    elmat(I,J) -= dNdx_(B,j)*N_(A)*(j==m)*(i==n)*(b3_+g2_)*weight;
                                    elmat(I,J) -= dNdx_(B,j)*N_(A)*(m==n)*(i==j)*(b1_+g1_)*weight;
                                }
                                else if constexpr (form == LinearFormulation::Eringen)
                                {
                                    elmat(I,J) += dNdx_(B,j)*N_(A)*(i==m)*(j==n)*nu_*weight;
                                    elmat(I,J) += dNdx_(B,j)*N_(A)*(j==m)*(i==n)*kappa_*weight;
                                    elmat(I,J) += dNdx_(B,j)*N_(A)*(m==n)*(i==j)*eta_*weight;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

template<LinearFormulation form>
void MILI::AssembleBottomLeftElementMatrix(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                            mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    const int trial_dof = trial_fe.GetDof();
    const int test_dof = test_fe.GetDof();
    const int dim = trial_fe.GetDim();
    double weight;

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
        test_fe.CalcShape(int_point, N_);
        trial_fe.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);

        weight = int_point.weight*Tr.Weight();

        if constexpr (form == LinearFormulation::Mindlin)
        {
            b1_ = material_->GetMatProp("b1")->Eval(Tr, int_point);
            b2_ = material_->GetMatProp("b2")->Eval(Tr, int_point);
            b3_ = material_->GetMatProp("b3")->Eval(Tr, int_point);
            g1_ = material_->GetMatProp("g1")->Eval(Tr, int_point);
            g2_ = material_->GetMatProp("g2")->Eval(Tr, int_point);
        }
        else if constexpr (form == LinearFormulation::Eringen)
        {
            eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point);
            nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point);
            kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point);
        }
        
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
                            if constexpr (form == LinearFormulation::Mindlin)
                            {
                                elmat(I,J) -= N_(B)*dNdx_(A,j)*(i==m)*(b2_+g2_)*weight;
                                elmat(I,J) -= N_(B)*dNdx_(A,i)*(j==m)*(b3_+g2_)*weight;
                                elmat(I,J) -= N_(B)*dNdx_(A,m)*(i==j)*(b1_+g1_)*weight;
                            }
                            else if constexpr (form == LinearFormulation::Eringen)
                            {
                                elmat(I,J) += N_(B)*dNdx_(A,j)*(i==m)*nu_*weight;
                                elmat(I,J) += N_(B)*dNdx_(A,i)*(j==m)*kappa_*weight;
                                elmat(I,J) += N_(B)*dNdx_(A,m)*(i==j)*eta_*weight;
                            }
                        }
                    }
                }
            }
        }
    }
}


void MILI::AssembleElementMatrix2(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                mfem::ElementTransformation& Tr, mfem::DenseMatrix& elmat)
{
    switch (block_)
    {
        case Block::TopRight:
            switch (form_)
            {
                case LinearFormulation::Mindlin:
                    AssembleTopRightElementMatrix<LinearFormulation::Mindlin>(trial_fe, test_fe, Tr, elmat);
                    break;

                case LinearFormulation::Eringen:
                    AssembleTopRightElementMatrix<LinearFormulation::Eringen>(trial_fe, test_fe, Tr, elmat);
                    break;

                default:
                    MFEM_ABORT("Invalid LinearFormulation.");
            };
            break;

        case Block::BottomLeft:
            switch (form_)
            {
                case LinearFormulation::Mindlin:
                    AssembleBottomLeftElementMatrix<LinearFormulation::Mindlin>(trial_fe, test_fe, Tr, elmat);
                    break;

                case LinearFormulation::Eringen:
                    AssembleBottomLeftElementMatrix<LinearFormulation::Eringen>(trial_fe, test_fe, Tr, elmat);
                    break;

                default:
                    MFEM_ABORT("Invalid LinearFormulation.");
            };
            break;

        default:
            MFEM_ABORT("Expected Block::TopRight or Block::BottomLeft for MixedBilinearForm assembly.");
    }
}

using MII = MicromorphicIsotropicIntegrator;

void MII::ComputeGreenLagrangeStrain()
{   
    const int dim = F_.Height();
    mfem::MultAtB(F_, F_, E_);
    for (int i=0; i<dim; i++){E_(i,i) -= 1.;}
    E_ *= 1./2;
}

template<NonlinearFormulation form>
void MII::ComputeRelativeStrain()
{   
    if constexpr (form == NonlinearFormulation::Eringen)
    {
        const int dim = F_.Height();
        mfem::MultAtB(F_, chi_, Eps_);
        for (int i=0; i<dim; i++) {Eps_(i,i) -= 1.;}
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        mfem::MultAtB(F_, F_minus_chi_, Eps_);
    }
}

void MII::ComputeDoubleStrain()
{
    const int dim = F_.Height();
    for (int i=0; i<dim; i++)
    {
        for (int j=0; j<dim; j++)
        {
            for (int k=0; k<dim; k++)
            {
                Gamma_(i,j,k) = 0.;
                for (int p=0; p<dim; p++)
                {
                    Gamma_(i,j,k) += F_(p,i)*Gradphi_(p,j,k);
                }
            }
        }
    }
}

template<NonlinearFormulation form>
void MII::ComputeIsotropicUnsymmetricPK2Stress()
{
    const int dim = S_.Height();
    for (int k=0; k<dim; k++)
    {
        for (int m=0; m<dim; m++)
        {
            S_(k,m) = 0.;
            S_(k,m) += 2.*(mu_+sigma_)*E_(k,m);
            for (int p=0; p<dim; p++) {S_(k,m) += (lambda_+tau_)*E_(p,p)*(k==m);}
            
            if constexpr (form == NonlinearFormulation::Eringen)
            {
                S_(k,m) += kappa_*Eps_(k,m);
                S_(k,m) += nu_*Eps_(m,k);
                for (int p=0; p<dim; p++) {S_(k,m) += eta_*Eps_(p,p)*(k==m);}
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                S_(k,m) += (kappa_+sigma_)*Eps_(m,k);
                S_(k,m) += (nu_+sigma_)*Eps_(k,m);
                for (int p=0; p<dim; p++) {S_(k,m) += (eta_+tau_)*Eps_(p,p)*(k==m);}
            }
        }
    }
}

template void MII::ComputeIsotropicUnsymmetricPK2Stress<NonlinearFormulation::Eringen>();
template void MII::ComputeIsotropicUnsymmetricPK2Stress<NonlinearFormulation::Physical>();

template<NonlinearFormulation form>
void MII::ComputeIsotropicPK2StressDifference()
{
    const int dim = S_.Height();
    if constexpr (form == NonlinearFormulation::Eringen)
    {
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) = 0.;
                S_(k,m) += 2.*sigma_*E_(k,m);
                S_(k,m) += (nu_-sigma_)*Eps_(k,m);
                S_(k,m) += (kappa_-sigma_)*Eps_(m,k);

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) += tau_*E_(p,p)*(k==m);
                    S_(k,m) += (eta_-tau_)*Eps_(p,p)*(k==m);
                }
            }
        }
    }
    else if constexpr (form == NonlinearFormulation::Physical)
    {
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) = 0.;
                S_(k,m) -= 2.*sigma_*E_(k,m);
                S_(k,m) -= nu_*Eps_(k,m);
                S_(k,m) -= kappa_*Eps_(m,k);

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) -= tau_*E_(p,p)*(k==m);
                    S_(k,m) -= eta_*Eps_(p,p)*(k==m);
                }
            }
        }
    }
}

template void MII::ComputeIsotropicPK2StressDifference<NonlinearFormulation::Eringen>();
template void MII::ComputeIsotropicPK2StressDifference<NonlinearFormulation::Physical>();

void MII::ComputeDoubleStress()
{
    const int dim = Gamma_.SizeI();
    for (int m=0; m<dim; m++)
    {
        for (int n=0; n<dim; n++)
        {
            for (int p=0; p<dim; p++)
            {
                M_(m,n,p) = 0.;
                for (int q=0; q<dim; q++)
                {
                    M_(m,n,p) += tau1_*(Gamma_(m,q,q)*(n==p)+Gamma_(q,q,n)*(m==p));
                    M_(m,n,p) += tau2_*(Gamma_(q,m,q)*(n==p)+Gamma_(q,q,p)*(m==n));
                    M_(m,n,p) += tau3_*Gamma_(q,q,m)*(n==p);
                    M_(m,n,p) += tau4_*Gamma_(n,q,q)*(m==p);
                    M_(m,n,p) += tau5_*(Gamma_(q,n,q)*(m==p)+Gamma_(p,q,q)*(m==n));
                    M_(m,n,p) += tau6_*Gamma_(q,p,q)*(m==n);
                }
                M_(m,n,p) += tau7_*Gamma_(n,p,m);
                M_(m,n,p) += tau8_*(Gamma_(p,m,n)+Gamma_(m,n,p));
                M_(m,n,p) += tau9_*Gamma_(n,m,p);
                M_(m,n,p) += tau10_*Gamma_(p,n,m);
                M_(m,n,p) += tau11_*Gamma_(m,p,n);
            }
        }   
    }
}

template<NonlinearFormulation form>
void MII::ComputeBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                mfem::ElementTransformation& Tr, 
                                const mfem::Array<const mfem::Vector*>& elfun,
                                mfem::Vector& elresvec)
{
    int I; // Aux. index;
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();
    const int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    F_minus_chi_.SetSize(dim);
    E_.SetSize(dim);
    Eps_.SetSize(dim);
    S_.SetSize(dim);
    tmp1_.SetSize(dim);
    elresvec.SetSize(dof_u*dim);

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elresvec = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        lambda_ = material_->GetMatProp("lambda")->Eval(Tr,int_point);
        mu_ = material_->GetMatProp("mu")->Eval(Tr,int_point);
        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point);

        // Compute the deformation and displacement gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                F_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    F_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) += static_cast<double>(i==j);

                chi_(i,j) = 0.;
                for (int D=0; D<dof_phi; D++)
                {
                    chi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
                chi_(i,j) += static_cast<double>(i==j);
            }
        }

        ComputeGreenLagrangeStrain();
        
        if constexpr (form == NonlinearFormulation::Eringen) 
        {
            ComputeRelativeStrain<NonlinearFormulation::Eringen>();
            ComputeIsotropicUnsymmetricPK2Stress<NonlinearFormulation::Eringen>();
        }
        else if constexpr (form == NonlinearFormulation::Physical) 
        {
            mfem::Add(F_, chi_, -1., F_minus_chi_);
            ComputeRelativeStrain<NonlinearFormulation::Physical>();
            ComputeIsotropicUnsymmetricPK2Stress<NonlinearFormulation::Physical>();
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
                    elresvec[I] += dNdx_u_(B,j)*tmp1_(j,i)*int_point.weight*Tr.Weight(); // Transposed
                }
            }
        }
    }
}

template<NonlinearFormulation form>
void MII::ComputeBAMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                mfem::ElementTransformation& Tr, 
                                const mfem::Array<const mfem::Vector*>& elfun, 
                                mfem::Vector& elresvec)
{
    int I; // Aux. index
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();
    const int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    dNdeta_phi_.SetSize(dof_phi, dim);
    dNdx_phi_.SetSize(dof_phi, dim);
    N_phi_.SetSize(dof_phi);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    F_minus_chi_.SetSize(dim);
    Gradphi_.SetSize(dim, dim, dim);
    E_.SetSize(dim);
    Eps_.SetSize(dim);
    Gamma_.SetSize(dim, dim, dim);
    S_.SetSize(dim);
    M_.SetSize(dim, dim, dim);
    tmp1_.SetSize(dim);
    tmp2_.SetSize(dim);
    tmp7_.SetSize(dim, dim, dim);
    tmp8_.SetSize(dim, dim, dim);
    elresvec.SetSize(dof_phi*dim*dim);

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point);
        tau1_ = material_->GetMatProp("tau1")->Eval(Tr,int_point);
        tau2_ = material_->GetMatProp("tau2")->Eval(Tr,int_point);
        tau3_ = material_->GetMatProp("tau3")->Eval(Tr,int_point);
        tau4_ = material_->GetMatProp("tau4")->Eval(Tr,int_point);
        tau5_ = material_->GetMatProp("tau5")->Eval(Tr,int_point);
        tau6_ = material_->GetMatProp("tau6")->Eval(Tr,int_point);
        tau7_ = material_->GetMatProp("tau7")->Eval(Tr,int_point);
        tau8_ = material_->GetMatProp("tau8")->Eval(Tr,int_point);
        tau9_ = material_->GetMatProp("tau9")->Eval(Tr,int_point);
        tau10_ = material_->GetMatProp("tau10")->Eval(Tr,int_point);
        tau11_ = material_->GetMatProp("tau11")->Eval(Tr,int_point);

        // Compute the deformation and displacement gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                 F_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    F_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) += static_cast<double>(i==j);

                chi_(i,j) = 0.;
                for (int k=0; k<dim; k++) {Gradphi_(i,j,k) = 0.;}
                for (int D=0; D<dof_phi; D++)
                {
                    chi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi_(i,j,k) += dNdx_phi_(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi_(i,j) += static_cast<double>(i==j);
            }
        }

        ComputeGreenLagrangeStrain();

        if constexpr (form == NonlinearFormulation::Eringen) 
        {
            ComputeRelativeStrain<NonlinearFormulation::Eringen>();
            ComputeIsotropicPK2StressDifference<NonlinearFormulation::Eringen>();
        }
        else if constexpr (form == NonlinearFormulation::Physical) 
        {
            mfem::Add(F_, chi_, -1., F_minus_chi_);
            ComputeRelativeStrain<NonlinearFormulation::Physical>();
            ComputeIsotropicPK2StressDifference<NonlinearFormulation::Physical>();
        }
        
        ComputeDoubleStrain();
        ComputeDoubleStress();
    
        // Tensor multiplications to transform M
        for (int k=0; k<dim; k++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int p=0; p<dim; p++)
                {
                    tmp7_(k,i,p) = 0.;
                    for (int n=0; n<dim; n++)
                    {
                        tmp7_(k,i,p) += F_(i,n)*M_(k,n,p);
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
                    tmp8_(k,i,j) = 0.;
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
                        elresvec[I] += dNdx_phi_(B,k)*tmp8_(k,i,j)*int_point.weight*Tr.Weight();
                    }
                    elresvec[I] += N_phi_(B)*tmp2_(j,i)*int_point.weight*Tr.Weight();
                }
            }
        }
    }
}

template<NonlinearFormulation form>
void MII::ComputeBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();
    const int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    phi_.SetSize(dim);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    F_minus_chi_.SetSize(dim);
    E_.SetSize(dim);
    Eps_.SetSize(dim);
    S_.SetSize(dim);
    dSdu_.SetSize(dim*dim, dof_u*dim);
    tmp1_.SetSize(dim*dim, dof_u*dim);
    elgradmat.SetSize(dof_u*dim, dof_u*dim);

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        lambda_ = material_->GetMatProp("lambda")->Eval(Tr,int_point);
        mu_ = material_->GetMatProp("mu")->Eval(Tr,int_point);
        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point);

        // Compute the deformation and displacement gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                Gradu_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
                
                phi_(i,j) = 0.;
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
                chi_(i,j) = phi_(i,j) + static_cast<double>(i==j);
            }
        }

        ComputeGreenLagrangeStrain();
        if constexpr (form == NonlinearFormulation::Eringen) 
        {
            ComputeRelativeStrain<NonlinearFormulation::Eringen>();
            ComputeIsotropicUnsymmetricPK2Stress<NonlinearFormulation::Eringen>();
        }
        else if constexpr (form == NonlinearFormulation::Physical) 
        {
            mfem::Add(F_, chi_, -1., F_minus_chi_);
            ComputeRelativeStrain<NonlinearFormulation::Physical>();
            ComputeIsotropicUnsymmetricPK2Stress<NonlinearFormulation::Physical>();
        }

        // Compute the derivatives of the unsymmetric PK2 stress
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                I = k*dim+m;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        dSdu_(I,J) = 0.;

                        if constexpr (form == NonlinearFormulation::Eringen) 
                        {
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
                        else if constexpr (form == NonlinearFormulation::Physical)
                        {
                            dSdu_(I,J) += (mu_+sigma_)*(dNdx_u_(H,k)*F_(v,m) + F_(v,k)*dNdx_u_(H,m));
                            dSdu_(I,J) += (nu_+sigma_)*(dNdx_u_(H,k)*F_minus_chi_(v,m) + F_(v,k)*dNdx_u_(H,m));
                            dSdu_(I,J) += (kappa_+sigma_)*(dNdx_u_(H,m)*F_minus_chi_(v,k) + F_(v,m)*dNdx_u_(H,k));

                            for (int p=0; p<dim; p++)
                            {
                                dSdu_(I,J) += (lambda_+tau_)*F_(v,p)*dNdx_u_(H,p)*(k==m);
                                dSdu_(I,J) += (eta_+tau_)*dNdx_u_(H,p)*(F_minus_chi_(v,p) + F_(v,p))*(k==m);
                            }
                        }
                    }
                }
            }
        }
        
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    tmp1_((j*dim+i),vH) = 0.;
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
                            elgradmat(I,J) += dNdx_u_(B,j)*tmp1_((j*dim+i),(v*dof_u+H))*int_point.weight*Tr.Weight();
                            for (int m=0; m<dim; m++)
                            {
                                elgradmat(I,J) += dNdx_u_(B,j)*S_(j,m)*dNdx_u_(H,m)*(i==v)*int_point.weight*Tr.Weight();
                            }
                        }
                    }
                }
            }
        }
    }
}

template<NonlinearFormulation form>
void MII::ComputeBLMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();
    const int dim = Tr.GetSpaceDim();

    dNdeta_u_.SetSize(dof_u,dim);
    dNdx_u_.SetSize(dof_u,dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    tmp1_.SetSize(dim*dim, dof_phi*dim*dim);
    dSdphi_.SetSize(dim*dim, dof_phi*dim*dim);
    elgradmat.SetSize(dof_u*dim, dof_phi*dim*dim);

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point);

        // Compute the deformation and displacement gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                Gradu_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
            }
        }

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
                            dSdphi_(I,J) = 0.;

                            if constexpr (form == NonlinearFormulation::Eringen)
                            {
                                dSdphi_(I,J) += eta_*N_phi_[H]*((v==w) + Gradu_(v,w))*(k==m);
                                dSdphi_(I,J) += kappa_*N_phi_[H]*((k==v) + Gradu_(v,k))*(m==w);
                                dSdphi_(I,J) += nu_*N_phi_[H]*((m==v) + Gradu_(v,m))*(k==w);
                            }
                            else if constexpr (form == NonlinearFormulation::Physical)
                            {
                                dSdphi_(I,J) -= (nu_+sigma_)*F_(v,k)*N_phi_[H]*(m==w);
                                dSdphi_(I,J) -= (kappa_+sigma_)*F_(v,m)*N_phi_[H]*(k==w);
                                dSdphi_(I,J) -= (eta_+tau_)*F_(v,w)*N_phi_[H]*(k==m);
                            }
                        }
                    }
                }
            }
        }
        
        // Push forward to the deformed configuration
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    tmp1_((j*dim+i),vwH) = 0.;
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
                        // Note that tmp1_ is transposed
                        elgradmat(I,vwH) += dNdx_u_(B,j)*tmp1_((j*dim+i),vwH)*int_point.weight*Tr.Weight();
                    }
                }
            }
        }
    }
}

template<NonlinearFormulation form>
void MII::ComputeBAMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();
    const int dim = Tr.GetSpaceDim();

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
    F_minus_chi_.SetSize(dim);
    E_.SetSize(dim);
    Eps_.SetSize(dim);
    Gamma_.SetSize(dim, dim, dim);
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

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point);
        tau1_ = material_->GetMatProp("tau1")->Eval(Tr,int_point);
        tau2_ = material_->GetMatProp("tau2")->Eval(Tr,int_point);
        tau3_ = material_->GetMatProp("tau3")->Eval(Tr,int_point);
        tau4_ = material_->GetMatProp("tau4")->Eval(Tr,int_point);
        tau5_ = material_->GetMatProp("tau5")->Eval(Tr,int_point);
        tau6_ = material_->GetMatProp("tau6")->Eval(Tr,int_point);
        tau7_ = material_->GetMatProp("tau7")->Eval(Tr,int_point);
        tau8_ = material_->GetMatProp("tau8")->Eval(Tr,int_point);
        tau9_ = material_->GetMatProp("tau9")->Eval(Tr,int_point);
        tau10_ = material_->GetMatProp("tau10")->Eval(Tr,int_point);
        tau11_ = material_->GetMatProp("tau11")->Eval(Tr,int_point);

        // Compute the deformation and displacement gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                Gradu_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);

                phi_(i,j) = 0.;
                for (int k=0; k<dim; k++) {Gradphi_(i,j,k) = 0.;}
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

        ComputeGreenLagrangeStrain();

        if constexpr (form == NonlinearFormulation::Eringen) 
        {
            ComputeRelativeStrain<NonlinearFormulation::Eringen>();
            ComputeIsotropicPK2StressDifference<NonlinearFormulation::Eringen>();
        }
        else if constexpr (form == NonlinearFormulation::Physical) 
        {
            mfem::Add(F_, chi_, -1., F_minus_chi_);
            ComputeRelativeStrain<NonlinearFormulation::Physical>();
            ComputeIsotropicPK2StressDifference<NonlinearFormulation::Physical>();
        }

        ComputeDoubleStrain();
        ComputeDoubleStress();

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
                        dSdu_(I,J) = 0.;

                        if constexpr (form == NonlinearFormulation::Eringen)
                        {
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
                        else if constexpr (form == NonlinearFormulation::Physical)
                        {
                            dSdu_(I,J) -= sigma_*(dNdx_u_(H,q)*F_(v,m) + F_(v,q)*dNdx_u_(H,m));
                            dSdu_(I,J) -= nu_*(dNdx_u_(H,q)*F_minus_chi_(v,m) + F_(v,q)*dNdx_u_(H,m));
                            dSdu_(I,J) -= kappa_*(dNdx_u_(H,m)*F_minus_chi_(v,q) + F_(v,m)*dNdx_u_(H,q));

                            for (int p=0; p<dim; p++)
                            {
                                dSdu_(I,J) -= tau_*F_(v,p)*dNdx_u_(H,p)*(q==m);
                                dSdu_(I,J) -= eta_*dNdx_u_(H,p)*(F_minus_chi_(v,p) + F_(v,p))*(q==m);
                            }
                        }
                    }
                }
            }
        }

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
                            dMdu_(I,J) = 0.;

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

        for (int j=0; j<dim; j++)
        {
            for(int m=0; m<dim; m++)
            {
                for (int n=0; n<dim; n++)
                {
                    tmp7_(m,n,j) = 0.;
                    for (int p=0; p<dim; p++)
                    {
                        tmp7_(m,n,j) += M_(m,n,p)*chi_(j,p);
                    }
                }
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int j=0; j<dim; j++)
                {
                    tmp8_(m,i,j) = 0.;
                    for (int n=0; n<dim; n++)
                    {
                        tmp8_(m,i,j) += F_(i,n)*tmp7_(m,n,j);
                    }
                }
            }
        }

        for (int k=0; k<dim; k++)
        {
            for (int i=0; i<dim; i++)
            {
                for (int p=0; p<dim; p++)
                {
                    I = dim*dim*k+dim*i+p;
                    for (int vH=0; vH<(dim*dof_u); vH++)
                    {
                        tmp1_(I,vH) = 0.;
                        for (int n=0; n<dim; n++)
                        {
                            tmp1_(I,vH) += F_(i,n)*dMdu_((dim*dim*k+dim*n+p),vH);
                        }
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
                    for (int vH=0; vH<(dim*dof_u); vH++)
                    {
                        I = dim*dim*k+dim*i+j;
                        tmp2_(I,vH) = 0.;
                        for (int p=0; p<dim; p++)
                        {
                            tmp2_(I,vH) += tmp1_((dim*dim*k+dim*i+p),vH)*chi_(j,p);
                        }
                    }
                }
            }
        }

        mfem::MultABt(S_, F_, tmp3_);

        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    I = j*dim+m;
                    tmp4_(I,vH) = 0.;
                    for (int q=0; q<dim; q++)
                    {
                        tmp4_(I,vH) += F_(j,q)*dSdu_((q*dim+m),vH);
                    }
                }
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    I = j*dim+i;
                    tmp5_(I,vH) = 0.;
                    for (int m=0; m<dim; m++)
                    {
                        tmp5_(I,vH) += tmp4_((j*dim+m),vH)*F_(i,m);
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
                                    elgradmat(I,J) += dNdx_phi_(B,k)*(k==v)*dNdx_u_(H,m)*tmp8_(m,i,j)*int_point.weight*Tr.Weight();
                                }
                                elgradmat(I,J) += dNdx_phi_(B,k)*tmp2_((dim*dim*k+dim*i+j),(v*dof_u+H))*int_point.weight*Tr.Weight();
                                elgradmat(I,J) += N_phi_(B)*dNdx_u_(H,k)*(j==v)*tmp3_(k,i)*int_point.weight*Tr.Weight();
                                elgradmat(I,J) += N_phi_(B)*tmp6_(j,k)*dNdx_u_(H,k)*(i==v)*int_point.weight*Tr.Weight();
                            }
                            elgradmat(I,J) += N_phi_(B)*tmp5_((j*dim+i),(v*dof_u+H))*int_point.weight*Tr.Weight();
                        }
                    }
                }
            }
        }
    }
}

template<NonlinearFormulation form>
void MII::ComputeBAMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux. indices
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();
    const int dim = Tr.GetSpaceDim();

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
    Gamma_.SetSize(dim, dim, dim);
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

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

        eta_ = material_->GetMatProp("eta")->Eval(Tr,int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr,int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr,int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr,int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr,int_point);
        tau1_ = material_->GetMatProp("tau1")->Eval(Tr,int_point);
        tau2_ = material_->GetMatProp("tau2")->Eval(Tr,int_point);
        tau3_ = material_->GetMatProp("tau3")->Eval(Tr,int_point);
        tau4_ = material_->GetMatProp("tau4")->Eval(Tr,int_point);
        tau5_ = material_->GetMatProp("tau5")->Eval(Tr,int_point);
        tau6_ = material_->GetMatProp("tau6")->Eval(Tr,int_point);
        tau7_ = material_->GetMatProp("tau7")->Eval(Tr,int_point);
        tau8_ = material_->GetMatProp("tau8")->Eval(Tr,int_point);
        tau9_ = material_->GetMatProp("tau9")->Eval(Tr,int_point);
        tau10_ = material_->GetMatProp("tau10")->Eval(Tr,int_point);
        tau11_ = material_->GetMatProp("tau11")->Eval(Tr,int_point);

        // Compute the deformation and displacement gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                Gradu_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);

                phi_(i,j) = 0.;
                for (int k=0; k<dim; k++) {Gradphi_(i,j,k) = 0.;}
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

        // Compute double stress and strain
        ComputeDoubleStrain();
        ComputeDoubleStress();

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
                            dSdphi_(I,J) = 0.;

                            if constexpr (form == NonlinearFormulation::Eringen)
                            {
                                dSdphi_(I,J) += (eta_-tau_)*N_phi_[H]*((v==w) + Gradu_(v,w))*(q==m);
                                dSdphi_(I,J) += (nu_-sigma_)*N_phi_[H]*((q==v) + Gradu_(v,q))*(m==w);
                                dSdphi_(I,J) += (kappa_-sigma_)*N_phi_[H]*((m==v) + Gradu_(v,m))*(q==w);
                            }
                            else if constexpr (form == NonlinearFormulation::Physical)
                            {
                                dSdphi_(I,J) += nu_*F_(v,q)*N_phi_[H]*(m==w);
                                dSdphi_(I,J) += kappa_*F_(v,m)*N_phi_[H]*(q==w);
                                dSdphi_(I,J) += eta_*F_(v,w)*N_phi_[H]*(q==m);
                            }
                        }
                    }
                }
            }
        }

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
                                dMdphi_(I,J) = tau1_*dNdx_phi_(H,w)*(m==v)*(n==p);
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

        for (int i=0; i<dim; i++)
        {
            for (int k=0; k<dim; k++)
            {
                for (int p=0; p<dim; p++)
                {
                    for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                    {
                        I = dim*dim*k+dim*i+p;
                        tmp1_(I,vwH) = 0.;
                        for (int n=0; n<dim; n++)
                        {
                            tmp1_(I,vwH) += F_(i,n)*dMdphi_((dim*dim*k+dim*n+p),vwH);
                        }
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
                    for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                    {
                        I = dim*dim*k+dim*i+j;
                        tmp2_(I,vwH) = 0.;
                        for (int p=0; p<dim; p++)
                        {
                            tmp2_(I,vwH) += tmp1_((dim*dim*k+dim*i+p),vwH)*chi_(j,p);
                        }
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
                    tmp7_(k,i,p) = 0.;
                    for (int n=0; n<dim; n++)
                    {
                        tmp7_(k,i,p) += F_(i,n)*M_(k,n,p);
                    }
                }
            }
        }

        for (int j=0; j<dim; j++)
        {
            for (int m=0; m<dim; m++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    I = j*dim+m;
                    tmp3_(I,vwH) = 0.;
                    for (int q=0; q<dim; q++)
                    {
                       tmp3_(I,vwH) += F_(j,q)*dSdphi_((dim*q+m),vwH);
                    }
                }
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vwH=0; vwH<(dim*dim*dof_phi); vwH++)
                {
                    I = j*dim+i;
                    tmp4_(I,vwH) = 0.;
                    for (int m=0; m<dim; m++)
                    {  
                        tmp4_(I,vwH) += tmp3_((dim*j+m),vwH)*F_(i,m); 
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
                                    elgradmat(I,J) += dNdx_phi_(B,k)*tmp2_((dim*dim*k+dim*i+j),J)*int_point.weight*Tr.Weight();
                                    elgradmat(I,J) += dNdx_phi_(B,k)*tmp7_(k,i,w)*N_phi_[H]*(j==v)*int_point.weight*Tr.Weight();
                                }
                                elgradmat(I,J) += N_phi_[B]*tmp4_((j*dim+i),J)*int_point.weight*Tr.Weight();
                            }
                        }
                    }
                }
            }
        }
    }
}

void MII::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                mfem::ElementTransformation& Tr, 
                                const mfem::Array<const mfem::Vector*>& elfun,
                                const mfem::Array<mfem::Vector*>& elvec)
{
    switch (formulation_)
    {
        case NonlinearFormulation::Eringen:
            ComputeBLMResidual<NonlinearFormulation::Eringen>(el, Tr, elfun, *elvec[0]);
            ComputeBAMResidual<NonlinearFormulation::Eringen>(el, Tr, elfun, *elvec[1]);
            break;
        
        case NonlinearFormulation::Physical:
            ComputeBLMResidual<NonlinearFormulation::Physical>(el, Tr, elfun, *elvec[0]);
            ComputeBAMResidual<NonlinearFormulation::Physical>(el, Tr, elfun, *elvec[1]);
            break;
        
        default:
            MFEM_ABORT("Formulation for MicromorphicIsotropicIntegrator invalid.");
            break;
    }
}

void MII::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{
    switch (formulation_)
    {
        case NonlinearFormulation::Eringen:
            ComputeBLMuGradient<NonlinearFormulation::Eringen>(el, Tr, elfun, *elmats(0,0));
            ComputeBLMphiGradient<NonlinearFormulation::Eringen>(el, Tr, elfun, *elmats(0,1));
            ComputeBAMuGradient<NonlinearFormulation::Eringen>(el, Tr, elfun, *elmats(1,0));
            ComputeBAMphiGradient<NonlinearFormulation::Eringen>(el, Tr, elfun, *elmats(1,1));
            break;
        
        case NonlinearFormulation::Physical:
            ComputeBLMuGradient<NonlinearFormulation::Physical>(el, Tr, elfun, *elmats(0,0));
            ComputeBLMphiGradient<NonlinearFormulation::Physical>(el, Tr, elfun, *elmats(0,1));
            ComputeBAMuGradient<NonlinearFormulation::Physical>(el, Tr, elfun, *elmats(1,0));
            ComputeBAMphiGradient<NonlinearFormulation::Physical>(el, Tr, elfun, *elmats(1,1));
            break;
        
        default:
            MFEM_ABORT("Formulation for MicromorphicIsotropicIntegrator invalid.");
            break;
    }
}

using MFI = MicromorphicFungIntegrator;

template<int dim>
int MFI::MapVoigt(const int i, const int j)
{
    if constexpr (dim == 2)
    {
        if ((i == 0 && j == 1) || (i == 1 && j == 0)) {return 2;} // 12
        return i; // For 11 and 22
    }
    else if constexpr (dim == 3)
    {
        if ((i == 1 && j == 2) || (i == 2 && j == 1)) {return 3;} // 23
        if ((i == 0 && j == 2) || (i == 2 && j == 0)) {return 4;} // 13
        if ((i == 0 && j == 1) || (i == 1 && j == 0)) {return 5;} // 12
        return i; // For 11, 22, and 33
    }
}

template int MFI::MapVoigt<2>(const int i, const int j);
template int MFI::MapVoigt<3>(const int i, const int j);

template<int dim>
void MFI::ComputeLambda()
{   
    if constexpr (dim == 2)
    {
        Lambda_ = A1_*std::pow(E_(0,0), 2);
        Lambda_ += A2_*std::pow(E_(1,1), 2);
        Lambda_ += 2.*A3_*E_(0,0)*E_(1,1);
        Lambda_ += A4_*std::pow(E_(0,1), 2);
        Lambda_ += 2.*A5_*E_(0,1)*E_(0,0);
        Lambda_ += 2.*A6_*E_(0,1)*E_(1,1);
    }
    else if constexpr (dim == 3)
    {
        Lambda_ = A1_*std::pow(E_(0,0), 2);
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
}

template void MFI::ComputeLambda<2>();
template void MFI::ComputeLambda<3>();

template<NonlinearFormulation form>
void MFI::ComputeFungUnsymmetricPK2Stress()
{
    const int dim = S_.Height();
    for (int k=0; k<dim; k++)
    {
        for (int m=0; m<dim; m++)
        {
            S_(k,m) = 0.;
            S_(k,m) += (a_/2.)*dLambdadE_(k,m)*std::exp(Lambda_);
            S_(k,m) += 2.*sigma_*E_(k,m);
            for (int p=0; p<dim; p++) {S_(k,m) += tau_*E_(p,p)*(k==m);}

            if constexpr (form == NonlinearFormulation::Eringen)
            {
                S_(k,m) += kappa_*Eps_(k,m);
                S_(k,m) += nu_*Eps_(m,k);
                for (int p=0; p<dim; p++) {S_(k,m) += eta_*Eps_(p,p)*(k==m);}
            }
            else if constexpr (form == NonlinearFormulation::Physical)
            {
                S_(k,m) += (nu_+sigma_)*Eps_(k,m);
                S_(k,m) += (kappa_+sigma_)*Eps_(m,k);
                for (int p=0; p<dim; p++) {S_(k,m) += (eta_+tau_)*Eps_(p,p)*(k==m);}
            }
        }
    }
}

template void MFI::ComputeFungUnsymmetricPK2Stress<NonlinearFormulation::Eringen>();
template void MFI::ComputeFungUnsymmetricPK2Stress<NonlinearFormulation::Physical>();
      
template<int dim>
void MFI::ComputedLambdadE()
{
    if constexpr (dim == 2)
    {
        dLambdadE_(0,0) = 2.*(A1_*E_(0,0) + A3_*E_(1,1) + A5_*E_(0,1));
        dLambdadE_(0,1) = 2.*(A4_*E_(0,1) + A5_*E_(0,0) + A6_*E_(1,1));
        dLambdadE_(1,0) = dLambdadE_(0,1);
        dLambdadE_(1,1) = 2.*(A2_*E_(1,1) + A3_*E_(0,0) + A6_*E_(0,1));
    }
    else if constexpr (dim == 3)
    {
        dLambdadE_(0,0) = 2.*(A1_*E_(0,0) + A3_*E_(1,1) + A5_*E_(0,1) + A11_*E_(2,2) + A14_*E_(0,2) + A19_*E_(1,2));
        dLambdadE_(0,1) = 2.*(A4_*E_(0,1) + A5_*E_(0,0) + A6_*E_(1,1) + A7_*E_(2,2) + A8_*E_(1,2) + A9_*E_(0,2));
        dLambdadE_(0,2) = 2.*(A9_*E_(0,1) + A13_*E_(0,2) + A14_*E_(0,0) + A15_*E_(1,1) + A16_*E_(2,2) + A17_*E_(1,2));
        dLambdadE_(1,0) = dLambdadE_(0,1);
        dLambdadE_(1,1) = 2.*(A2_*E_(1,1) + A3_*E_(0,0) + A6_*E_(0,1) + A12_*E_(2,2) + A15_*E_(0,2) + A20_*E_(1,2));
        dLambdadE_(1,2) = 2.*(A8_*E_(0,1) + A17_*E_(0,2) + A18_*E_(1,2) + A19_*E_(0,0) + A20_*E_(1,1) + A21_*E_(2,2));
        dLambdadE_(2,0) = dLambdadE_(0,2);
        dLambdadE_(2,1) = dLambdadE_(1,2);
        dLambdadE_(2,2) = 2.*(A7_*E_(0,1) + A10_*E_(2,2) + A11_*E_(0,0) + A12_*E_(1,1) + A16_*E_(0,2) + A21_*E_(1,2));
    }
}

template void MFI::ComputedLambdadE<2>();
template void MFI::ComputedLambdadE<3>();

template<int dim>
void MFI::ComputeA()
{
    if constexpr (dim == 2)
    {
        A_(0,0) = 2.*A1_;
        A_(1,1) = 2.*A2_;
        A_(0,1) = A_(1,0) = 2.*A3_;
        A_(2,2) = 2.*A4_;
        A_(2,0) = A_(0,2) = 2.*A5_;
        A_(2,1) = A_(1,2) = 2.*A6_;
    }
    else if constexpr (dim == 3)
    {
        A_(0,0) = 2.*A1_;
        A_(1,1) = 2.*A2_;
        A_(0,1) = A_(1,0) = 2.*A3_;
        A_(5,5) = 2.*A4_;
        A_(5,0) = A_(0,5) = 2.*A5_;
        A_(5,1) = A_(1,5) = 2.*A6_;
        A_(5,2) = A_(2,5) = 2.*A7_;
        A_(5,3) = A_(3,5) = 2.*A8_;
        A_(5,4) = A_(4,5) = 2.*A9_;
        A_(2,2) = 2.*A10_;
        A_(0,2) = A_(2,0) = 2.*A11_;
        A_(1,2) = A_(2,1) = 2.*A12_;
        A_(4,4) = 2.*A13_;
        A_(4,0) = A_(0,4) = 2.*A14_;
        A_(4,1) = A_(1,4) = 2.*A15_;
        A_(4,2) = A_(2,4) = 2.*A16_;
        A_(4,3) = A_(3,4) = 2.*A17_;
        A_(3,3) = 2.*A18_;
        A_(3,0) = A_(0,3) = 2.*A19_;
        A_(3,1) = A_(1,3) = 2.*A20_;
        A_(3,2) = A_(2,3) = 2.*A21_;
    }
}

template void MFI::ComputeA<2>();
template void MFI::ComputeA<3>();

template<NonlinearFormulation form, int dim>
void MFI::ComputeFungBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                        mfem::ElementTransformation& Tr, 
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::Vector& elresvec)
{
    int I; // Aux. index;
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    phi_.SetSize(dim);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    F_minus_chi_.SetSize(dim);
    E_.SetSize(dim);
    Eps_.SetSize(dim);
    S_.SetSize(dim);
    tmp1_.SetSize(dim);
    dLambdadE_.SetSize(dim);
    elresvec.SetSize(dof_u*dim);

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elresvec = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        a_ = material_->GetMatProp("a")->Eval(Tr, int_point);
        A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point);
        A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point);
        A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point);
        A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point);
        A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point);
        A6_ = material_->GetMatProp("A6")->Eval(Tr, int_point);
        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point);

        if constexpr (dim == 3)
        {
            A7_ = material_->GetMatProp("A7")->Eval(Tr, int_point);
            A8_ = material_->GetMatProp("A8")->Eval(Tr, int_point);
            A9_ = material_->GetMatProp("A9")->Eval(Tr, int_point);
            A10_ = material_->GetMatProp("A10")->Eval(Tr, int_point);
            A11_ = material_->GetMatProp("A11")->Eval(Tr, int_point);
            A12_ = material_->GetMatProp("A12")->Eval(Tr, int_point);
            A13_ = material_->GetMatProp("A13")->Eval(Tr, int_point);
            A14_ = material_->GetMatProp("A14")->Eval(Tr, int_point);
            A15_ = material_->GetMatProp("A15")->Eval(Tr, int_point);
            A16_ = material_->GetMatProp("A16")->Eval(Tr, int_point);
            A17_ = material_->GetMatProp("A17")->Eval(Tr, int_point);
            A18_ = material_->GetMatProp("A18")->Eval(Tr, int_point);
            A19_ = material_->GetMatProp("A19")->Eval(Tr, int_point);
            A20_ = material_->GetMatProp("A20")->Eval(Tr, int_point);
            A21_ = material_->GetMatProp("A21")->Eval(Tr, int_point);
        }

        // Compute displacement and deformation gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                Gradu_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);

                phi_(i,j) = 0.;
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
                chi_(i,j) = phi_(i,j) + static_cast<double>(i==j);
            }
        }

        ComputeGreenLagrangeStrain();

        if constexpr (dim == 2)
        {
            ComputeLambda<2>();
            ComputedLambdadE<2>();
        }
        else if constexpr (dim == 3)
        {
            ComputeLambda<3>();
            ComputedLambdadE<3>();
        }

        if constexpr (form == NonlinearFormulation::Eringen) 
        {
            ComputeRelativeStrain<NonlinearFormulation::Eringen>();
            ComputeFungUnsymmetricPK2Stress<NonlinearFormulation::Eringen>();
        }
        else if constexpr (form == NonlinearFormulation::Physical) 
        {
            mfem::Add(F_, chi_, -1., F_minus_chi_);
            ComputeRelativeStrain<NonlinearFormulation::Physical>();
            ComputeFungUnsymmetricPK2Stress<NonlinearFormulation::Physical>();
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
                    elresvec[I] += dNdx_u_(B,j)*tmp1_(j,i)*int_point.weight*Tr.Weight(); // Transposed
                }
            }
        }
    }
}

template void MFI::ComputeFungBLMResidual<NonlinearFormulation::Eringen, 2>(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                                    mfem::ElementTransformation& Tr, 
                                                                    const mfem::Array<const mfem::Vector*>& elfun,
                                                                    mfem::Vector& elresvec);
template void MFI::ComputeFungBLMResidual<NonlinearFormulation::Eringen, 3>(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                                    mfem::ElementTransformation& Tr, 
                                                                    const mfem::Array<const mfem::Vector*>& elfun,
                                                                    mfem::Vector& elresvec);
template void MFI::ComputeFungBLMResidual<NonlinearFormulation::Physical, 2>(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                                    mfem::ElementTransformation& Tr, 
                                                                    const mfem::Array<const mfem::Vector*>& elfun,
                                                                    mfem::Vector& elresvec);
template void MFI::ComputeFungBLMResidual<NonlinearFormulation::Physical, 3>(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                                    mfem::ElementTransformation& Tr, 
                                                                    const mfem::Array<const mfem::Vector*>& elfun,
                                                                    mfem::Vector& elresvec);

template<NonlinearFormulation form, int dim>
void MFI::ComputeFungBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::DenseMatrix& elgradmat)
{
    int I, J, K, L; // Aux. indices
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();

    dNdeta_u_.SetSize(dof_u, dim);
    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);    
    Gradu_.SetSize(dim);
    phi_.SetSize(dim);
    F_.SetSize(dim);
    chi_.SetSize(dim);
    F_minus_chi_.SetSize(dim);
    E_.SetSize(dim);
    Eps_.SetSize(dim);
    S_.SetSize(dim);
    dSdu_.SetSize(dim*dim, dof_u*dim);
    tmp1_.SetSize(dim*dim, dof_u*dim);
    dLambdadE_.SetSize(dim);
    A_.SetSize(dim*(dim+1)/2);
    elgradmat.SetSize(dof_u*dim, dof_u*dim);

    const int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

    elgradmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcDShape(int_point, dNdeta_u_);
        mfem::Mult(dNdeta_u_, Tr.InverseJacobian(), dNdx_u_);
        el[1]->CalcShape(int_point, N_phi_);

        a_ = material_->GetMatProp("a")->Eval(Tr, int_point);
        A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point);
        A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point);
        A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point);
        A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point);
        A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point);
        A6_ = material_->GetMatProp("A6")->Eval(Tr, int_point);
        eta_ = material_->GetMatProp("eta")->Eval(Tr, int_point);
        nu_ = material_->GetMatProp("nu")->Eval(Tr, int_point);
        kappa_ = material_->GetMatProp("kappa")->Eval(Tr, int_point);
        tau_ = material_->GetMatProp("tau")->Eval(Tr, int_point);
        sigma_ = material_->GetMatProp("sigma")->Eval(Tr, int_point);

        if constexpr (dim == 3)
        {
            A7_ = material_->GetMatProp("A7")->Eval(Tr, int_point);
            A8_ = material_->GetMatProp("A8")->Eval(Tr, int_point);
            A9_ = material_->GetMatProp("A9")->Eval(Tr, int_point);
            A10_ = material_->GetMatProp("A10")->Eval(Tr, int_point);
            A11_ = material_->GetMatProp("A11")->Eval(Tr, int_point);
            A12_ = material_->GetMatProp("A12")->Eval(Tr, int_point);
            A13_ = material_->GetMatProp("A13")->Eval(Tr, int_point);
            A14_ = material_->GetMatProp("A14")->Eval(Tr, int_point);
            A15_ = material_->GetMatProp("A15")->Eval(Tr, int_point);
            A16_ = material_->GetMatProp("A16")->Eval(Tr, int_point);
            A17_ = material_->GetMatProp("A17")->Eval(Tr, int_point);
            A18_ = material_->GetMatProp("A18")->Eval(Tr, int_point);
            A19_ = material_->GetMatProp("A19")->Eval(Tr, int_point);
            A20_ = material_->GetMatProp("A20")->Eval(Tr, int_point);
            A21_ = material_->GetMatProp("A21")->Eval(Tr, int_point);
        }

        // Compute displacement and deformation gradients
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                Gradu_(i,j) = 0.;
                for (int C=0; C<dof_u; C++)
                {
                    Gradu_(i,j) += dNdx_u_(C,j)*(*elfun[0])[i*dof_u+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);

                phi_(i,j) = 0.;
                for (int D=0; D<dof_phi; D++)
                {
                    phi_(i,j) += N_phi_(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                }
                chi_(i,j) = phi_(i,j) + static_cast<double>(i==j);
            }
        }

        ComputeGreenLagrangeStrain();

        if constexpr (dim == 2)
        {
            ComputeLambda<2>();
            ComputedLambdadE<2>();
            ComputeA<2>();
        }
        else if constexpr (dim == 3)
        {
            ComputeLambda<3>();
            ComputedLambdadE<3>();
            ComputeA<3>();
        }

        if constexpr (form == NonlinearFormulation::Eringen) 
        {
            ComputeRelativeStrain<NonlinearFormulation::Eringen>();
            ComputeFungUnsymmetricPK2Stress<NonlinearFormulation::Eringen>();
        }
        else if constexpr (form == NonlinearFormulation::Physical) 
        {
            mfem::Add(F_, chi_, -1., F_minus_chi_);
            ComputeRelativeStrain<NonlinearFormulation::Physical>();
            ComputeFungUnsymmetricPK2Stress<NonlinearFormulation::Physical>();
        }

        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                I = k*dim+m;

                if constexpr (dim == 2) {K = MapVoigt<2>(k,m);}
                else if constexpr (dim == 3) {K = MapVoigt<3>(k,m);}

                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof_u; H++)
                    {
                        J = v*dof_u+H;
                        dSdu_(I,J) = 0.;

                        // Fung contribution is the same for both formulations
                        for (int n=0; n<dim; n++)
                        {
                            for (int p=0; p<=n; p++) // Prevents double-counting
                            {
                                if constexpr (dim == 2) {L = MapVoigt<2>(n,p);}
                                else if constexpr (dim == 3) {L = MapVoigt<3>(n,p);}
                                
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_u_(H,p)*(n==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_u_(H,n)*(p==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_u_(H,n)*Gradu_(v,p)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_u_(H,p)*Gradu_(v,n)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_u_(H,p)*(n==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_u_(H,n)*(p==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_u_(H,n)*Gradu_(v,p)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_u_(H,p)*Gradu_(v,n)*std::exp(Lambda_);     
                            }
                        }

                        if constexpr (form == NonlinearFormulation::Eringen)
                        {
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
                        else if constexpr (form == NonlinearFormulation::Physical)
                        {
                            dSdu_(I,J) += sigma_*(dNdx_u_(H,k)*F_(v,m) + F_(v,k)*dNdx_u_(H,m));
                            dSdu_(I,J) += (nu_+sigma_)*(dNdx_u_(H,k)*F_minus_chi_(v,m) + F_(v,k)*dNdx_u_(H,m));
                            dSdu_(I,J) += (kappa_+sigma_)*(dNdx_u_(H,m)*F_minus_chi_(v,k) + F_(v,m)*dNdx_u_(H,k));

                            for (int p=0; p<dim; p++)
                            {
                                dSdu_(I,J) += tau_*F_(v,p)*dNdx_u_(H,p)*(k==m);
                                dSdu_(I,J) += (eta_+tau_)*dNdx_u_(H,p)*(F_minus_chi_(v,p) + F_(v,p))*(k==m);
                            }
                        }
                    }
                }
            }
        }
        
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof_u); vH++)
                {
                    I = j*dim+i;
                    tmp1_(I,vH) = 0.;
                    for (int m=0; m<dim; m++)
                    {
                        tmp1_(I,vH) += dSdu_((j*dim+m),vH)*F_(i,m);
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
                            elgradmat(I,J) += dNdx_u_(B,j)*tmp1_((j*dim+i),(v*dof_u+H))*int_point.weight*Tr.Weight();
                            for (int m=0; m<dim; m++)
                            {
                                elgradmat(I,J) += dNdx_u_(B,j)*S_(j,m)*dNdx_u_(H,m)*(i==v)*int_point.weight*Tr.Weight();
                            }
                        }
                    }
                }
            }
        }
    }
}

template void MFI::ComputeFungBLMuGradient<NonlinearFormulation::Eringen, 2>(const mfem::Array<const mfem::FiniteElement*>& el,
                                                                                mfem::ElementTransformation& Tr,
                                                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                                                mfem::DenseMatrix& elgradmat);
template void MFI::ComputeFungBLMuGradient<NonlinearFormulation::Eringen, 3>(const mfem::Array<const mfem::FiniteElement*>& el,
                                                                                mfem::ElementTransformation& Tr,
                                                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                                                mfem::DenseMatrix& elgradmat);
template void MFI::ComputeFungBLMuGradient<NonlinearFormulation::Physical, 2>(const mfem::Array<const mfem::FiniteElement*>& el,
                                                                                mfem::ElementTransformation& Tr,
                                                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                                                mfem::DenseMatrix& elgradmat);
template void MFI::ComputeFungBLMuGradient<NonlinearFormulation::Physical, 3>(const mfem::Array<const mfem::FiniteElement*>& el,
                                                                                mfem::ElementTransformation& Tr,
                                                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                                                mfem::DenseMatrix& elgradmat);

void MFI::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                            mfem::ElementTransformation& Tr, 
                            const mfem::Array<const mfem::Vector*>& elfun,
                            const mfem::Array<mfem::Vector*>& elvec)
{
    const int dim = Tr.GetSpaceDim();
    switch (formulation_)
    {
        case NonlinearFormulation::Eringen:
            if (dim == 2) {ComputeFungBLMResidual<NonlinearFormulation::Eringen, 2>(el, Tr, elfun, *elvec[0]);}
            else if (dim == 3) {ComputeFungBLMResidual<NonlinearFormulation::Eringen, 3>(el, Tr, elfun, *elvec[0]);}
            else {MFEM_ABORT("Invalid dimension (dim = " + std::to_string(dim) + ") encountered.");}
            ComputeBAMResidual<NonlinearFormulation::Eringen>(el, Tr, elfun, *elvec[1]);
            break;

        case NonlinearFormulation::Physical:
            if (dim == 2) {ComputeFungBLMResidual<NonlinearFormulation::Physical, 2>(el, Tr, elfun, *elvec[0]);}
            else if (dim == 3) {ComputeFungBLMResidual<NonlinearFormulation::Physical, 3>(el, Tr, elfun, *elvec[0]);}
            else {MFEM_ABORT("Invalid dimension (dim = " + std::to_string(dim) + ") encountered.");}
            ComputeBAMResidual<NonlinearFormulation::Physical>(el, Tr, elfun, *elvec[1]);
            break;
        
        default:
            MFEM_ABORT("Formulation for MicromorphicFungIntegrator invalid.");
    }
}

void MFI::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{
    const int dim = Tr.GetSpaceDim();
    switch (formulation_)
    {
        case NonlinearFormulation::Eringen:
            if (dim == 2) {ComputeFungBLMuGradient<NonlinearFormulation::Eringen, 2>(el, Tr, elfun, *elmats(0,0));}
            else if (dim == 3) {ComputeFungBLMuGradient<NonlinearFormulation::Eringen, 3>(el, Tr, elfun, *elmats(0,0));}
            else {MFEM_ABORT("Invalid dimension (dim = " + std::to_string(dim) + ") encountered.");}
            ComputeBLMphiGradient<NonlinearFormulation::Eringen>(el, Tr, elfun, *elmats(0,1));
            ComputeBAMuGradient<NonlinearFormulation::Eringen>(el, Tr, elfun, *elmats(1,0));
            ComputeBAMphiGradient<NonlinearFormulation::Eringen>(el, Tr, elfun, *elmats(1,1));
            break;
        
        case NonlinearFormulation::Physical:
            if (dim == 2) {ComputeFungBLMuGradient<NonlinearFormulation::Physical, 2>(el, Tr, elfun, *elmats(0,0));}
            else if (dim == 3) {ComputeFungBLMuGradient<NonlinearFormulation::Physical, 3>(el, Tr, elfun, *elmats(0,0));}
            else {MFEM_ABORT("Invalid dimension (dim = " + std::to_string(dim) + ") encountered.");}
            ComputeBLMphiGradient<NonlinearFormulation::Physical>(el, Tr, elfun, *elmats(0,1));
            ComputeBAMuGradient<NonlinearFormulation::Physical>(el, Tr, elfun, *elmats(1,0));
            ComputeBAMphiGradient<NonlinearFormulation::Physical>(el, Tr, elfun, *elmats(1,1));
            break;

        default:
            MFEM_ABORT("Formulation for MicromorphicFungIntegrator invalid.");
    }
}

using MPK1TI = MicromorphicPK1TractionIntegrator;

void MPK1TI::SetTractionCoefficient(mfem::VectorCoefficient* T, const int space, const bool owns_T)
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

void MPK1TI::ComputeForceTractionResidual(const mfem::FiniteElement& el, 
                                            mfem::ElementTransformation& Tr, 
                                            mfem::Vector& el_trac_vec)
{
    const int dof = el.GetDof();
    const int dim = Tr.GetSpaceDim();

    N_u_.SetSize(dof);
    T_vec_.SetSize(dim);
    el_trac_vec.SetSize(dof*dim);
    
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    el_trac_vec = 0.;
    if (T_ == nullptr) {return;} // return with null vector if T_ is not set

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcShape(int_point, N_u_);
        
        // Compute compute PK1 traction vector
        T_->Eval(T_vec_, Tr, int_point);
        T_vec_ *= Tr.Weight() * int_point.weight;
 
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                el_trac_vec[i*dof+B] -= N_u_[B] * T_vec_[i];
            }
        }
    }
}

void MPK1TI::ComputeDoubleTractionResidual(const mfem::FiniteElement& el,
                                            mfem::ElementTransformation& Tr,
                                            mfem::Vector& el_dub_trac_vec)
{
    int I; // Aux index
    const int dof = el.GetDof();
    const int dim = Tr.GetSpaceDim();

    N_phi_.SetSize(dof);
    DT_vec_.SetSize(dim*dim);
    el_dub_trac_vec.SetSize(dof*dim*dim);

    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    el_dub_trac_vec = 0.;
    if (DT_ == nullptr) {return;} // return with null vector if DT_ is not set

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcShape(int_point, N_phi_);
        
        // Compute PK1 double traction vector
        DT_->Eval(DT_vec_, Tr, int_point);
        DT_vec_ *= Tr.Weight() * int_point.weight;

        for(int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int B=0; B<dof; B++)
                {
                    I = (dim*i+j)*dof+B;
                    el_dub_trac_vec[I] -= N_phi_[B] * DT_vec_[dim*i+j];
                }
            }
        }
    }
}

void MPK1TI::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec)
{
    ComputeForceTractionResidual(*el[0], Tr, *elvec[0]);
    ComputeDoubleTractionResidual(*el[1], Tr, *elvec[1]);
}

void MPK1TI::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{
    const int dof_u = el[0]->GetDof();
    const int dof_phi = el[1]->GetDof();
    const int dim = Tr.GetSpaceDim();

    elmats(0,0)->SetSize(dof_u*dim);
    *elmats(0,0) = 0.;

    elmats(0,1)->SetSize(dof_u*dim, dof_phi*dim*dim);
    *elmats(0,1) = 0.;

    elmats(1,0)->SetSize(dof_phi*dim*dim, dof_u*dim);
    *elmats(1,0) = 0.;

    elmats(1,1)->SetSize(dof_phi*dim*dim);
    *elmats(1,1) = 0.;
}

MPK1TI::~MicromorphicPK1TractionIntegrator()
{
    if (owns_T_) {delete T_;}
    if (owns_DT_) {delete DT_;}
}
