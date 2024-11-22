#include "MicromorphicIntegrator.hpp"

MicromorphicIntegrator::MicromorphicIntegrator(mfem::Coefficient& Lambda, mfem::Coefficient& Mu, mfem::Coefficient& b_1,
                                                mfem::Coefficient& b_2, mfem::Coefficient& b_3, mfem::Coefficient& g_1,
                                                mfem::Coefficient& g_2, Block block)
{
    Lambda_ = &Lambda;
    Mu_ = &Mu;
    b_1_ = &b_1;
    b_2_ = &b_2;
    b_3_ = &b_3;
    g_1_ = &g_1;
    g_2_ = &g_2;

    MFEM_VERIFY(block == Block::TopLeft, "This constructor of MicromorphicIntegrator must be used with Block::TopLeft.");
    block_ = block;
}

MicromorphicIntegrator::MicromorphicIntegrator(mfem::Coefficient& b_1, mfem::Coefficient& b_2, mfem::Coefficient& b_3, 
                                                mfem::Coefficient& g_1, mfem::Coefficient& g_2, Block block)
{
    b_1_ = &b_1;
    b_2_ = &b_2;
    b_3_ = &b_3;
    g_1_ = &g_1;
    g_2_ = &g_2;

    MFEM_VERIFY((block == Block::TopRight) || (block == Block::BottomLeft), 
                "This constructor of MicromorphicIntegrator must be used with Block::TopRight or Block::BottomLeft.");
    block_ = block;
}

MicromorphicIntegrator::MicromorphicIntegrator(mfem::Coefficient& b_1, mfem::Coefficient& b_2, mfem::Coefficient& b_3, 
                                                mfem::Coefficient& A_1, mfem::Coefficient& A_2, mfem::Coefficient& A_3,
                                                mfem::Coefficient& A_4, mfem::Coefficient& A_5, mfem::Coefficient& A_8,
                                                mfem::Coefficient& A_10, mfem::Coefficient& A_11, mfem::Coefficient& A_13,
                                                mfem::Coefficient& A_14, mfem::Coefficient& A_15, Block block)
{
    b_1_ = &b_1;
    b_2_ = &b_2;
    b_3_ = &b_3;
    A_1_ = &A_1;
    A_2_ = &A_2;
    A_3_ = &A_3;
    A_4_ = &A_4;
    A_5_ = &A_5;
    A_8_ = &A_8;
    A_10_ = &A_10;
    A_11_ = &A_11;
    A_13_ = &A_13;
    A_14_ = &A_14;
    A_15_ = &A_15;

    MFEM_VERIFY(block == Block::BottomRight, "This constructor of MicromorphicIntegrator must be used with Block::BottomRight.");
    block_ = block;
}

void MicromorphicIntegrator::AssembleElementMatrix(const mfem::FiniteElement &el, mfem::ElementTransformation &Tr, 
                                                    mfem::DenseMatrix &elmat)
{
    int dof = el.GetDof();
    int dim = el.GetDim();
    int row, col;
    double Lambda, Mu, b_1, b_2, b_3, g_1, g_2;
    double A_1, A_2, A_3, A_4, A_5, A_8, A_10, A_11, A_13, A_14, A_15;

    if (block_ == Block::TopLeft) {elmat.SetSize(dim*dof);}
    else if (block_ == Block::BottomRight) {elmat.SetSize(dim*dim*dof);}
    else {MFEM_ABORT("Expected Block::TopLeft and Block::BottomRight for BilinearForm assembly.");}

    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);
    N_.SetSize(dof);
    elmat = 0.0;

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    for (int ip = 0; ip < ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
        el.CalcShape(int_point, N_);

        b_1 = b_1_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b_2 = b_2_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b_3 = b_3_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

        if (block_ == Block::TopLeft)
        {
            Lambda = Lambda_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            Mu = Mu_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            g_1 = g_1_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            g_2 = g_2_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();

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
                                elmat((dof*i+B),(dof*m+A)) += dNdx_(B,j)*dNdx_(A,j)*(i==m)*(Mu+b_2+2.*g_2);
                                elmat((dof*i+B),(dof*m+A)) += dNdx_(B,j)*dNdx_(A,i)*(j==m)*(Mu+b_3+2.*g_2);
                                elmat((dof*i+B),(dof*m+A)) += dNdx_(B,j)*dNdx_(A,m)*(i==j)*(Lambda+b_1+2.*g_1);
                            }
                        }
                    }
                }
            }
        }
        else if (block_ == Block::BottomRight)
        {
            A_1 = A_1_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_2 = A_2_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_3 = A_3_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_4 = A_4_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_5 = A_5_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_8 = A_8_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_10 = A_10_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_11 = A_11_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_13 = A_13_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_14 = A_14_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
            A_15 = A_15_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        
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
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,n)*(k==m)*(i==j)*A_1;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,i)*(m==n)*(j==k)*A_1;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,j)*(m==n)*(i==k)*A_2;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,m)*(k==n)*(i==j)*A_2;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,k)*(m==n)*(i==j)*A_3;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,n)*(i==m)*(j==k)*A_4;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,m)*(i==n)*(j==k)*A_5;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,n)*(j==m)*(i==k)*A_5;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,m)*(j==n)*(i==k)*A_8;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,k)*(i==m)*(j==n)*A_10;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,i)*(j==m)*(k==n)*A_11;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,j)*(k==m)*(i==n)*A_11;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,j)*(i==m)*(k==n)*A_13;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,k)*(j==m)*(i==n)*A_14;
                                        elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += dNdx_(B,k)*dNdx_(A,i)*(k==m)*(j==n)*A_15;
                                    }
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N_(B)*N_(A)*(i==m)*(j==n)*b_2;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N_(B)*N_(A)*(j==m)*(i==n)*b_3;
                                    elmat(((dim*i+j)*dof+B),((dim*m+n)*dof+A)) += N_(B)*N_(A)*(m==n)*(i==j)*b_1;
                                }
                            }
                        }
                    }
                }
            }
        }  
    }
}

void MicromorphicIntegrator::AssembleElementMatrix2(const mfem::FiniteElement &trial_fe, const mfem::FiniteElement &test_fe, 
                                                    mfem::ElementTransformation &Tr, mfem::DenseMatrix &elmat)
{
    int trial_dof = trial_fe.GetDof();
    int test_dof = test_fe.GetDof();
    int dim = trial_fe.GetDim();
    double b_1, b_2, b_3, g_1, g_2;

    if (block_ == Block::TopRight) 
    {
        elmat.SetSize(test_dof*dim, trial_dof*dim*dim);
        dNdeta_.SetSize(test_dof, dim);
        dNdx_.SetSize(test_dof, dim);
        N_.SetSize(trial_dof);
    }
    else if (block_ == Block::BottomLeft) 
    {
        elmat.SetSize(test_dof*dim*dim, trial_dof*dim);
        dNdeta_.SetSize(trial_dof, dim);
        dNdx_.SetSize(trial_dof, dim);
        N_.SetSize(test_dof);
    }
    else {MFEM_ABORT("Expected Block::TopRight and Block::BottomLeft for MixedBilinearForm assembly.");}
    
    elmat = 0.0;    
    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(trial_fe.GetGeomType(), 2*trial_fe.GetOrder());
   
    for(int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);

        b_1 = b_1_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b_2 = b_2_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        b_3 = b_3_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g_1 = g_1_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        g_2 = g_2_->Eval(Tr, int_point) * int_point.weight * Tr.Weight();
        
        if (block_ == Block::TopRight)
        {
            test_fe.CalcDShape(int_point, dNdeta_);
            mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
            trial_fe.CalcShape(int_point, N_);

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
                                    elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) -= dNdx_(B,j)*N_(A)*(i==m)*(j==n)*(b_2+g_2);
                                    elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) -= dNdx_(B,j)*N_(A)*(j==m)*(i==n)*(b_3+g_2);
                                    elmat((i*test_dof+B),((m*dim+n)*trial_dof+A)) -= dNdx_(B,j)*N_(A)*(m==n)*(i==j)*(b_1+g_1);
                                }
                            }
                        }
                    }
                }
            }
        }
        else if (block_ == Block::BottomLeft)
        {
            test_fe.CalcShape(int_point, N_);
            trial_fe.CalcDShape(int_point, dNdeta_);
            mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);
            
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
                                elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) -= N_(B)*dNdx_(A,j)*(i==m)*(b_2+g_2);
                                elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) -= N_(B)*dNdx_(A,i)*(j==m)*(b_3+g_2);
                                elmat(((dim*i+j)*test_dof+B),(m*trial_dof+A)) -= N_(B)*dNdx_(A,m)*(i==j)*(b_1+g_1);
                            }
                        }
                    }
                }
            }
        }
    }  
}
