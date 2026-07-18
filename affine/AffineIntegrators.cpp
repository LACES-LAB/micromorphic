#include "AffineIntegrators.hpp"

using AFI = AffineFungIntegrator;

template<int dim>
int AFI::MapVoigt(const int i, const int j)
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

// Explicit instantiations of 2-D and 3-D cases
template int AFI::MapVoigt<2>(const int i, const int j);
template int AFI::MapVoigt<3>(const int i, const int j);

void AFI::ComputeE()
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

template<int dim>
void AFI::ComputeLambda()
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

// Explicit instantiations of 2-D and 3-D cases 
template void AFI::ComputeLambda<2>();
template void AFI::ComputeLambda<3>();
      
template<int dim>
void AFI::ComputedLambdadE()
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

// Explicit instantiations of 2-D and 3-D cases 
template void AFI::ComputedLambdadE<2>();
template void AFI::ComputedLambdadE<3>();

template<int dim>
void AFI::ComputeA()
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

// Explicit instantiations of 2-D and 3-D cases
template void AFI::ComputeA<2>();
template void AFI::ComputeA<3>();

template<int dim>
void AFI::ComputeFungBLMResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                const mfem::Vector& elfun, mfem::Vector& elvect)
{
    int I; // Aux. index;
    int dof = el.GetDof();

    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);  
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    tmp1_.SetSize(dim);
    dLambdadE_.SetSize(dim);
    E_.SetSize(dim);
    elvect.SetSize(dof*dim);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 3*el.GetOrder());

    elvect = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);

        a_ = material_->GetMatProp("a")->Eval(Tr, int_point);
        A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point);
        A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point);
        A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point);
        A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point);
        A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point);
        A6_ = material_->GetMatProp("A6")->Eval(Tr, int_point);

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

        // Compute displacement gradient and deformation gradient
        Gradu_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof; C++)
                {
                    Gradu_(i,j) += dNdx_(C,j)*elfun[i*dof+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
            }
        }

        ComputeE(); // Green-Lagrange strain stored in E_

        if constexpr (dim == 2)
        {
            ComputeLambda<2>(); // Exponential energy
            ComputedLambdadE<2>(); // Exponential energy derivative stored in dLambdadE_
        }
        else if constexpr (dim == 3)
        {
            // Same quantities as computed for dim == 2
            ComputeLambda<3>();
            ComputedLambdadE<3>();
        }

        // Compute stress measure S
        S_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += (a_/2.)*dLambdadE_(k,m)*std::exp(Lambda_);
            }
        }

        // Push forward S
        mfem::MultABt(S_, F_, tmp1_);

        // Compute the residual vector
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                I = i*dof+B;
                for (int j=0; j<dim; j++)
                {
                    elvect[I] += dNdx_(B,j) * tmp1_(j,i) * int_point.weight * Tr.Weight(); // Transposed
                }
            }
        }
    }
}

// Explicit instantiations of 2-D and 3-D cases
template void AFI::ComputeFungBLMResidual<2>(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                                const mfem::Vector& elfun, mfem::Vector& elvect);
template void AFI::ComputeFungBLMResidual<3>(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                                const mfem::Vector& elfun, mfem::Vector& elvect);

template<int dim>
void AFI::ComputeFungBLMuGradient(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::DenseMatrix& elmat)
{
    int I, J, K, L; // Aux. indices
    int dof = el.GetDof();

    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);  
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    dSdu_.SetSize(dim*dim, dof*dim);
    tmp1_.SetSize(dim*dim, dof*dim);
    E_.SetSize(dim);
    dLambdadE_.SetSize(dim);
    A_.SetSize(dim*(dim+1)/2);
    elmat.SetSize(dof*dim, dof*dim);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 3*el.GetOrder());

    elmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);

        a_ = material_->GetMatProp("a")->Eval(Tr, int_point);
        A1_ = material_->GetMatProp("A1")->Eval(Tr, int_point);
        A2_ = material_->GetMatProp("A2")->Eval(Tr, int_point);
        A3_ = material_->GetMatProp("A3")->Eval(Tr, int_point);
        A4_ = material_->GetMatProp("A4")->Eval(Tr, int_point);
        A5_ = material_->GetMatProp("A5")->Eval(Tr, int_point);
        A6_ = material_->GetMatProp("A6")->Eval(Tr, int_point);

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
        
        // Compute displacement gradient and deformation gradient
        Gradu_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof; C++)
                {
                    Gradu_(i,j) += dNdx_(C,j)*elfun[i*dof+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
            }
        }

        ComputeE(); // Green-Lagrange strain stored in E_

        if constexpr (dim == 2)
        {
            ComputeLambda<2>(); // Exponential energy
            ComputedLambdadE<2>(); // Exponential energy derivative stored in dLambdadE_
            ComputeA<2>(); // Material tensor A_{klmn} stored in A_
        }
        else if constexpr (dim == 3)
        {
            // Same quantities as computed for dim == 2
            ComputeLambda<3>();
            ComputedLambdadE<3>();
            ComputeA<3>();
        }

        // Compute stress measure S and its derivatives dSdu
        S_ = 0.;
        dSdu_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += (a_/2.)*dLambdadE_(k,m)*std::exp(Lambda_);

                I = k*dim+m;
                if constexpr (dim == 2) {K = MapVoigt<2>(k,m);}
                else if constexpr (dim == 3) {K = MapVoigt<3>(k,m);}

                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof; H++)
                    {
                        J = v*dof+H;
                        for (int n=0; n<dim; n++)
                        {
                            for (int p=0; p<=n; p++) // Prevents double-counting for Voigt
                            {
                                if constexpr (dim == 2) {L = MapVoigt<2>(n,p);}
                                else if constexpr (dim == 3) {L = MapVoigt<3>(n,p);}
                                
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_(H,p)*(n==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_(H,n)*(p==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_(H,n)*Gradu_(v,p)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*A_(K,L)*dNdx_(H,p)*Gradu_(v,n)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_(H,p)*(n==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_(H,n)*(p==v)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_(H,n)*Gradu_(v,p)*std::exp(Lambda_);
                                dSdu_(I,J) += (a_/4.)*dLambdadE_(k,m)*dLambdadE_(n,p)*dNdx_(H,p)*Gradu_(v,n)*std::exp(Lambda_);     
                            }
                        }
                    }
                }
            }
        }
        
        // Push forward dSdu_ 
        tmp1_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof); vH++)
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
            for (int B=0; B<dof; B++)
            {
                I = i*dof+B;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof; H++)
                    {
                        J = v*dof+H;
                        for (int j=0; j<dim; j++)
                        {
                            // Note that both tmp1 and S are transposed
                            elmat(I,J) += dNdx_(B,j) * tmp1_((j*dim+i),(v*dof+H)) * int_point.weight * Tr.Weight();
                            for (int m=0; m<dim; m++)
                            {
                                elmat(I,J) += dNdx_(B,j) * S_(j,m) * dNdx_(H,m) * (i==v) * int_point.weight * Tr.Weight();
                            }
                        }
                    }
                }
            }
        }
    }
}

// Explicit instantiations of 2-D and 3-D cases
template void AFI::ComputeFungBLMuGradient<2>(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                                const mfem::Vector& elfun, mfem::DenseMatrix& elmat);
template void AFI::ComputeFungBLMuGradient<3>(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                                const mfem::Vector& elfun, mfem::DenseMatrix& elmat);

void AFI::AssembleElementVector(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                const mfem::Vector& elfun, mfem::Vector& elvect)
{
    const int dim = Tr.GetSpaceDim();
    if (dim == 2) {ComputeFungBLMResidual<2>(el, Tr, elfun, elvect);}
    else if (dim == 3) {ComputeFungBLMResidual<3>(el, Tr, elfun, elvect);}
    else {MFEM_ABORT("Invalid dimension (dim = " + std::to_string(dim) + ") encountered.");}
}

void AFI::AssembleElementGrad(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                const mfem::Vector& elfun, mfem::DenseMatrix& elmat)
{
    const int dim = Tr.GetSpaceDim();
    if (dim == 2) {ComputeFungBLMuGradient<2>(el, Tr, elfun, elmat);}
    else if (dim == 3) {ComputeFungBLMuGradient<3>(el, Tr, elfun, elmat);}
    else {MFEM_ABORT("Invalid dimension (dim = " + std::to_string(dim) + ") encountered.");}
}

using AII = AffineIsotropicIntegrator;

void AII::AssembleElementVector(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                const mfem::Vector& elfun, mfem::Vector& elvect)
{
    int I; // Aux. index;
    int dof = el.GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);   
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    tmp1_.SetSize(dim);
    elvect.SetSize(dof*dim);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 3*el.GetOrder());

    elvect = 0.; // Initialize element residual vector to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);

        mu_ = material_->GetMatProp("mu")->Eval(Tr, int_point);
        lambda_ = material_->GetMatProp("lambda")->Eval(Tr, int_point);

        // Compute displacement and deformation gradient 
        Gradu_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof; C++)
                {
                    Gradu_(i,j) += dNdx_(C,j)*elfun[i*dof+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
            }
        }

        // Compute stress measure S
        S_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += mu_*(Gradu_(k,m)+Gradu_(m,k));

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) += lambda_*Gradu_(p,p)*(k==m);
                    S_(k,m) += mu_*Gradu_(p,k)*Gradu_(p,m);

                    for (int r=0; r<dim; r++)
                    {
                        S_(k,m) += lambda_*(Gradu_(r,p)*Gradu_(r,p)/2.)*(k==m);
                    }
                }
            }
        }

        // Push forward S
        mfem::MultABt(S_, F_, tmp1_);

        // Compute the residual vector
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                I = i*dof+B;
                for (int j=0; j<dim; j++)
                {
                    elvect[I] += dNdx_(B,j) * tmp1_(j,i)  * int_point.weight * Tr.Weight();; // Transposed
                }
            }
        }
    }
}

void AII::AssembleElementGrad(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                const mfem::Vector& elfun, mfem::DenseMatrix& elmat)
{
    int I, J; // Aux. indices
    int dof = el.GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_.SetSize(dof, dim);
    dNdx_.SetSize(dof, dim);   
    Gradu_.SetSize(dim);
    F_.SetSize(dim);
    S_.SetSize(dim);
    dSdu_.SetSize(dim*dim, dof*dim);
    tmp1_.SetSize(dim*dim, dof*dim);
    elmat.SetSize(dof*dim, dof*dim);

    const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    elmat = 0.; // Set element gradient matrix to zero
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcDShape(int_point, dNdeta_);
        mfem::Mult(dNdeta_, Tr.InverseJacobian(), dNdx_);

        mu_ = material_->GetMatProp("mu")->Eval(Tr, int_point);
        lambda_ = material_->GetMatProp("lambda")->Eval(Tr, int_point);

        // Compute the displacement and deformation gradients
        Gradu_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int C=0; C<dof; C++)
                {
                    Gradu_(i,j) += dNdx_(C,j)*elfun[i*dof+C];
                }
                F_(i,j) = Gradu_(i,j) + static_cast<double>(i==j);
            }
        }

        // Compute stress measure S and its derivatives dSdu
        S_ = 0.;
        dSdu_ = 0.;
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                S_(k,m) += mu_*(Gradu_(k,m)+Gradu_(m,k));

                for (int p=0; p<dim; p++)
                {
                    S_(k,m) += lambda_*Gradu_(p,p)*(k==m);
                    S_(k,m) += mu_*Gradu_(p,k)*Gradu_(p,m);

                    for (int r=0; r<dim; r++)
                    {
                        S_(k,m) += lambda_*(Gradu_(r,p)*Gradu_(r,p)/2.)*(k==m);
                    }
                }

                I = k*dim+m;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof; H++)
                    {
                        J = v*dof+H;
                        dSdu_(I,J) += lambda_*dNdx_(H,v)*(k==m);
                        dSdu_(I,J) += mu_*(dNdx_(H,m)*(k==v) + dNdx_(H,k)*(m==v));
                        dSdu_(I,J) += mu_*(dNdx_(H,k)*Gradu_(v,m) + dNdx_(H,m)*Gradu_(v,k));

                        for (int p=0; p<dim; p++)
                        {
                            dSdu_(I,J) += lambda_*dNdx_(H,p)*Gradu_(v,p)*(k==m);
                        }
                    }
                }
            }
        }
        
        // Push forward dSdu_
        tmp1_ = 0.;
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int vH=0; vH<(dim*dof); vH++)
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
            for (int B=0; B<dof; B++)
            {
                I = i*dof+B;
                for (int v=0; v<dim; v++)
                {
                    for (int H=0; H<dof; H++)
                    {
                        J = v*dof+H;
                        for (int j=0; j<dim; j++)
                        {
                            // Note that both tmp1 and S are transposed
                            elmat(I,J) += dNdx_(B,j) * tmp1_((j*dim+i),(v*dof+H)) * int_point.weight * Tr.Weight();
                            for (int m=0; m<dim; m++)
                            {
                                elmat(I,J) += dNdx_(B,j) * S_(j,m) * dNdx_(H,m) * (i==v) * int_point.weight * Tr.Weight();
                            }
                        }
                    }
                }
            }
        }
    }
}

using APK1TI = AffinePK1TractionIntegrator;

void APK1TI::SetTractionCoefficient(mfem::VectorCoefficient* T, const bool owns_T)
{
    if ((T_ != nullptr) && owns_T) {delete T_;}
    T_ = T;
    owns_T_ = owns_T;
}

void APK1TI::AssembleElementVector(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::Vector& elvect)
{
    int dof = el.GetDof();
    int dim = Tr.GetSpaceDim();

    N_.SetSize(dof);
    T_vec_.SetSize(dim);
    elvect.SetSize(dof*dim);
    
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el.GetGeomType(), 2*el.GetOrder());

    elvect = 0.;
    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el.CalcShape(int_point, N_);
        
        // Compute nominal Cauchy traction vector
        T_->Eval(T_vec_, Tr, int_point);
        T_vec_ *= Tr.Weight() * int_point.weight;
 
        for (int i=0; i<dim; i++)
        {
            for (int B=0; B<dof; B++)
            {
                elvect[i*dof+B] -= N_[B]*T_vec_[i];
            }
        }
    }
}

void APK1TI::AssembleElementGrad(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                const mfem::Vector& elfun, mfem::DenseMatrix& elmat)
{
    // No linearization is required for PK1 tractions expressed in the current configuration
    int dof = el.GetDof();
    int dim = Tr.GetSpaceDim();

    elmat.SetSize(dof*dim);
    elmat = 0.;
}

APK1TI::~AffinePK1TractionIntegrator()
{
    if (owns_T_) {delete T_;}
}
