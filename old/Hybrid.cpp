
// DISCLAIMER: THE FUNCTIONS IN THIS FILE ARE NOT CORRECT

// Assemble the hybrid total/updated lagrangian element residual vectors
void AssembleHybridElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<const mfem::Vector*>& el_def_data,
                                    const mfem::Array<mfem::Vector*>& elvec);

// Assemble the hybrid total/updated lagrangian element gradient matrices
void AssembleHybridElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                const mfem::Array<const mfem::Vector*>& el_def_data,
                                const mfem::Array2D<mfem::DenseMatrix*>& elmats);


void FDMI::AssembleHybridElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                            mfem::ElementTransformation& Tr, 
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            const mfem::Array<const mfem::Vector*>& el_def_data,
                                            const mfem::Array<mfem::Vector*>& elvec)
{
    ComputeHybridFiniteDeformationBLMResidual(el, Tr, elfun, el_def_data, material_, *elvec[0]);
    ComputeHybridFiniteDeformationBAMResidual(el, Tr, elfun, el_def_data, material_, *elvec[1]);
}

void FDMI::AssembleHybridElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        const mfem::Array<const mfem::Vector*>& el_def_data,
                                        const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{
    ComputeHybridFiniteDeformationBLMuGradient(el, Tr, elfun, el_def_data, material_, *elmats(0,0));
    ComputeHybridFiniteDeformationBLMphiGradient(el, Tr, elfun, el_def_data, material_, *elmats(0,1));
    ComputeHybridFiniteDeformationBAMuGradient(el, Tr, elfun, el_def_data, material_, *elmats(1,0));
    ComputeHybridFiniteDeformationBAMphiGradient(el, Tr, elfun, el_def_data, material_, *elmats(1,1));
}

void ComputeHybridFiniteDeformationBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                mfem::ElementTransformation& Tr, 
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                const mfem::Array<const mfem::Vector*>& el_def_data,
                                                MicromorphicMaterial* MicroMat, mfem::Vector& elresvec)
{
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix phi, Gradu, F, F_geo, S, dNdeta_u, dNdx_u, tmp1, tmp2;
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
    F_geo.SetSize(dim,dim);
    S.SetSize(dim,dim);
    elresvec.SetSize(dof_u*dim);
    tmp1.SetSize(dim,dim);
    tmp2.SetSize(dim,dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

        // Compute phi, displacement gradient, and deformation gradient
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
                
                // Deformation gradient from previous geometry update
                F_geo(i,j) = (*el_def_data[0])[ip*dim*dim+i*dim+j]; 
                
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
        mfem::Mult(F_geo, S, tmp1);
        mfem::MultABt(tmp1, F_geo, tmp2);
        mfem::Mult(F, tmp2, tmp1);
        mfem::MultABt(tmp1, F, tmp2);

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

void ComputeHybridFiniteDeformationBAMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                                mfem::ElementTransformation& Tr, 
                                                const mfem::Array<const mfem::Vector*>& elfun, 
                                                const mfem::Array<const mfem::Vector*>& el_def_data,
                                                MicromorphicMaterial* MicroMat, mfem::Vector& elresvec)
{
    double eta, nu, kappa, tau, sigma, tau1, tau2, tau3;
    double tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    mfem::Vector N_phi;
    mfem::DenseMatrix phi, Gradu, F, F_geo, chi, chi_geo, SS, tmp3, tmp4;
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
    F_geo.SetSize(dim,dim);
    chi.SetSize(dim,dim);
    chi_geo.SetSize(dim,dim);
    SS.SetSize(dim,dim);
    M.SetSize(dim,dim,dim);
    tmp1.SetSize(dim,dim,dim);
    tmp2.SetSize(dim,dim,dim);
    tmp3.SetSize(dim,dim);
    tmp4.SetSize(dim,dim);
    elresvec.SetSize(dof_phi*dim*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

                // Deformation gradient from previous geometry update
                F_geo(i,j) = (*el_def_data[0])[ip*dim*dim+i*dim+j]; 

                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi(i,j,k) += dNdx_phi(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi(i,j) = phi(i,j) + static_cast<double>(i==j);

                // Micro deformation gradient from the previous geometry update
                chi_geo(i,j) = (*el_def_data[1])[ip*dim*dim+i*dim+j];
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
                        for (int q=0; q<dim; q++)
                        {
                            tmp1(i,n,p) += F(i,q)*F_geo(q,m)*M(m,n,p);
                        }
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
                        for (int q=0; q<dim; q++)
                        {
                            tmp2(i,j,p) += F(j,q)*F_geo(q,n)*tmp1(i,n,p);
                        }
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
                        for (int q=0; q<dim; q++)
                        {
                            tmp1(i,j,k) += tmp2(i,j,p)*chi_geo(q,p)*chi(k,q);
                        }
                    }
                }
            }
        }

        // Transform SS
        mfem::Mult(F_geo, SS, tmp3);
        mfem::MultABt(tmp3, F_geo, tmp4);
        mfem::Mult(F, tmp4, tmp3);
        mfem::MultABt(tmp3, F, tmp4);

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

void ComputeHybridFiniteDeformationBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                const mfem::Array<const mfem::Vector*>& el_def_data,
                                                MicromorphicMaterial* MicroMat, mfem::DenseMatrix& elgradmat)
{
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix phi, Gradu, F, F_geo, S, dNdeta_u, dNdx_u, dSdu;
    mfem::DenseMatrix tmp1, tmp2, tmp3, tmp4, tmp5;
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
    F_geo.SetSize(dim,dim);
    S.SetSize(dim,dim);
    dSdu.SetSize(dim*dim,dof_u*dim);
    tmp1.SetSize(dim,dim);
    tmp2.SetSize(dim,dim);
    tmp3.SetSize(dim*dim,dof_u*dim);
    tmp4.SetSize(dim*dim,dof_u*dim);
    tmp5.SetSize(dim,dim);
    elgradmat.SetSize(dof_u*dim, dof_u*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

        // Compute phi, displacement gradient, and deformation gradient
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

                // Deformation gradient from previous geometry update
                F_geo(i,j) = (*el_def_data[0])[ip*dim*dim+i*dim+j]; 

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
                        dSdu((k*dim+m),(v*dof_u+H)) += (mu+sigma)*(dNdx_u(H,m)*(k==v) + dNdx_u(H,k)*(m==v));
                        dSdu((k*dim+m),(v*dof_u+H)) += (mu+sigma)*(dNdx_u(H,k)*Gradu(v,m) + dNdx_u(H,m)*Gradu(v,k));
                        dSdu((k*dim+m),(v*dof_u+H)) += eta*dNdx_u(H,v)*(k==m);
                        dSdu((k*dim+m),(v*dof_u+H)) += kappa*(dNdx_u(H,k)*(m==v) + dNdx_u(H,k)*phi(v,m));
                        dSdu((k*dim+m),(v*dof_u+H)) += nu*(dNdx_u(H,m)*(k==v) + dNdx_u(H,m)*phi(v,k));

                        for (int p=0; p<dim; p++)
                        {
                            dSdu((k*dim+m),(v*dof_u+H)) += (lambda+tau)*dNdx_u(H,p)*Gradu(v,p)*(k==m);
                            dSdu((k*dim+m),(v*dof_u+H)) += eta*dNdx_u(H,p)*phi(v,p)*(k==m);
                        }
                    }
                }
            }
        }

        // Push forward S
        mfem::Mult(F_geo, S, tmp1);
        mfem::MultABt(tmp1, F_geo, tmp5);

        // Part A of the formulation
        mfem::MultABt(tmp5, F, tmp1);

        // Part C of the formulation
        mfem::Mult(F, tmp5, tmp2);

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
                        for (int q=0; q<dim; q++)
                        {
                            tmp3((j*dim+m),vH) += F(j,q)*F_geo(q,k)*dSdu((k*dim+m),vH);
                        }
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
                        for (int q=0; q<dim; q++)
                        {
                            tmp4((j*dim+i),vH) += tmp3((j*dim+m),vH)*F_geo(q,m)*F(i,q);
                        }
                    }
                }
            }
        }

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

void ComputeHybridFiniteDeformationBLMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                const mfem::Array<const mfem::Vector*>& el_def_data,
                                                MicromorphicMaterial* MicroMat, mfem::DenseMatrix& elgradmat)
{
    double lambda, mu, eta, nu, kappa, tau, sigma;
    mfem::DenseMatrix Gradu, F, F_geo, dNdeta_u, dNdx_u, tmp1, tmp2, dSdphi;
    mfem::Vector N_phi;

    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdeta_u.SetSize(dof_u,dim);
    dNdx_u.SetSize(dof_u,dim);
    N_phi.SetSize(dof_phi);    
    Gradu.SetSize(dim,dim);
    F.SetSize(dim,dim);
    F_geo.SetSize(dim,dim);
    tmp1.SetSize(dim*dim,dof_phi*dim*dim);
    tmp2.SetSize(dim*dim,dof_phi*dim*dim);
    dSdphi.SetSize(dim*dim,dof_phi*dim*dim);
    elgradmat.SetSize(dof_u*dim,dof_phi*dim*dim);
    
    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

        // Compute phi, displacement gradient, and deformation gradient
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

                // Deformation gradient from previous geometry update
                F_geo(i,j) = (*el_def_data[0])[ip*dim*dim+i*dim+j]; 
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
                            dSdphi((k*dim+m),((v*dim+w)*dof_phi+H)) += eta*N_phi[H]*((v==w) + Gradu(v,w))*(k==m);
                            dSdphi((k*dim+m),((v*dim+w)*dof_phi+H)) += kappa*N_phi[H]*((k==v) + Gradu(v,k))*(m==w);
                            dSdphi((k*dim+m),((v*dim+w)*dof_phi+H)) += nu*N_phi[H]*((m==v) + Gradu(v,m))*(k==w);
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
                        for (int q=0; q<dim; q++)
                        {
                            tmp1((j*dim+m),vwH) += F(j,q)*F_geo(q,k)*dSdphi((k*dim+m),vwH);
                        }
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
                        for (int q=0; q<dim; q++)
                        {
                            tmp2((j*dim+i),vwH) += tmp1((j*dim+m),vwH)*F_geo(q,m)*F(i,q);
                        }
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

void ComputeHybridFiniteDeformationBAMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                const mfem::Array<const mfem::Vector*>& el_def_data,
                                                MicromorphicMaterial* MicroMat, mfem::DenseMatrix& elgradmat)
{
    double eta, nu, kappa, tau, sigma, tau1, tau2, tau3;
    double tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    mfem::Vector N_phi;
    mfem::DenseMatrix phi, Gradu, F, F_geo, chi, chi_geo, SS, dMdu, dSSdu;
    mfem::DenseMatrix dNdeta_u, dNdx_u, dNdeta_phi, dNdx_phi;
    mfem::DenseMatrix tmp4, tmp5, tmp6, tmp7, tmp8, tmp9, tmp10;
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
    F_geo.SetSize(dim,dim);
    chi.SetSize(dim,dim);
    chi_geo.SetSize(dim,dim);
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
    tmp10.SetSize(dim,dim);
    elgradmat.SetSize(dof_phi*dim*dim, dof_u*dim);

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

                // Deformation gradient from previous geometry update
                F_geo(i,j) = (*el_def_data[0])[ip*dim*dim+i*dim+j]; 

                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi(i,j,k) += dNdx_phi(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi(i,j) = phi(i,j) + static_cast<double>(i==j);

                // Micro deformation gradient from the previous geometry update
                chi_geo(i,j) = (*el_def_data[1])[ip*dim*dim+i*dim+j];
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
                        dSSdu((q*dim+m),(v*dof_u+H)) += sigma*(dNdx_u(H,m)*(q==v) + dNdx_u(H,q)*(m==v));
                        dSSdu((q*dim+m),(v*dof_u+H)) += sigma*(dNdx_u(H,q)*Gradu(v,m) + Gradu(v,q)*dNdx_u(H,m));
                        dSSdu((q*dim+m),(v*dof_u+H)) += (eta-tau)*dNdx_u(H,v)*(q==m);
                        dSSdu((q*dim+m),(v*dof_u+H)) += (kappa-sigma)*(dNdx_u(H,q)*(m==v) + dNdx_u(H,q)*phi(v,m));
                        dSSdu((q*dim+m),(v*dof_u+H)) += (nu-sigma)*(dNdx_u(H,m)*(q==v) + dNdx_u(H,m)*phi(v,q));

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
                        for (int q=0; q<dim; q++)
                        {
                            tmp1(m,n,k) += M(m,n,p)*chi_geo(q,p)*chi(k,q);
                        }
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
                        for (int q=0; q<dim; q++)
                        {
                            for (int i=0; i<dim; i++)
                            {
                                tmp2(i,j,k) += F_geo(i,m)*F(j,q)*F_geo(q,n)*tmp1(m,n,k);
                            }
                        }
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
                        for (int q=0; q<dim; q++)
                        {
                            for (int j=0; j<dim; j++)
                            {
                                tmp3(i,j,k) += F(i,q)*F_geo(q,m)*F_geo(j,n)*tmp1(m,n,k);
                            }
                        }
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
                            for (int q=0; q<dim; q++)
                            {
                                tmp4((dim*dim*i+dim*n+p),vH) += F(i,q)*F_geo(q,m)*dMdu((dim*dim*m+dim*n+p),vH);
                            }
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
                            for (int q=0; q<dim; q++)
                            {
                                tmp5((dim*dim*i+dim*j+p),vH) += F(j,q)*F_geo(q,n)*tmp4((dim*dim*i+dim*n+p),vH);
                            }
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
                            for (int q=0; q<dim; q++)
                            {
                                tmp4((dim*dim*i+dim*j+k),vH) += tmp5((dim*dim*i+dim*j+p),vH)*chi_geo(q,p)*chi(k,q);
                            }
                        }
                    }
                }
            }
        }

        // Push forward SS
        mfem::Mult(F_geo, SS, tmp6);
        mfem::MultABt(tmp6, F_geo, tmp10);

        // Part H of the formulation
        mfem::MultABt(tmp10, F, tmp6);
        
        // Part N of the formulation
        mfem::Mult(F, tmp10, tmp9);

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
                        for (int r=0; r<dim; r++)
                        {
                            tmp7((j*dim+m),vH) += F(j,r)*F_geo(r,q)*dSSdu((q*dim+m),vH);
                        }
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
                        for (int r=0; r<dim; r++)
                        {
                            tmp8((j*dim+i),vH) += tmp7((j*dim+m),vH)*F_geo(r,m)*F(i,r);
                        }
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

void ComputeHybridFiniteDeformationBAMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                    mfem::ElementTransformation& Tr,
                                                    const mfem::Array<const mfem::Vector*>& elfun,
                                                    const mfem::Array<const mfem::Vector*>& el_def_data,
                                                    MicromorphicMaterial* MicroMat, mfem::DenseMatrix& elgradmat)
{
    double eta, nu, kappa, tau, sigma, tau1, tau2, tau3;
    double tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11;
    mfem::Vector N_phi;
    mfem::DenseMatrix phi, Gradu, F, F_geo, chi, chi_geo, SS, dMdphi, dSSdphi;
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
    F_geo.SetSize(dim,dim);
    chi.SetSize(dim,dim);
    chi_geo.SetSize(dim,dim);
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

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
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

                // Deformation gradient from previous geometry update
                F_geo(i,j) = (*el_def_data[0])[ip*dim*dim+i*dim+j]; 

                for (int D=0; D<dof_phi; D++)
                {
                    phi(i,j) += N_phi(D)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    for (int k=0; k<dim; k++)
                    {
                        Gradphi(i,j,k) += dNdx_phi(D,k)*(*elfun[1])[(dim*i+j)*dof_phi+D];
                    }
                }
                chi(i,j) = phi(i,j) + static_cast<double>(i==j);

                // Micro deformation gradient from previous geometry update
                chi_geo(i,j) = (*el_def_data[1])[ip*dim*dim+i*dim+j]; 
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
                            dSSdphi((q*dim+m),((v*dim+w)*dof_phi+H)) += (eta-tau)*N_phi[H]*((v==w) + Gradu(v,w))*(q==m);
                            dSSdphi((q*dim+m),((v*dim+w)*dof_phi+H)) += (kappa-sigma)*N_phi[H]*((q==v) + Gradu(v,q))*(m==w);
                            dSSdphi((q*dim+m),((v*dim+w)*dof_phi+H)) += (nu-sigma)*N_phi[H]*((m==v) + Gradu(v,m))*(q==w);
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
                            for (int q=0; q<dim; q++)
                            {
                                tmp1((dim*dim*i+dim*n+p),vwH) += F(i,q)*F_geo(q,m)*dMdphi((dim*dim*m+dim*n+p),vwH);
                            }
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
                            for (int q=0; q<dim; q++)
                            {
                                tmp2((dim*dim*i+dim*j+p),vwH) += F(j,q)*F_geo(q,n)*tmp1((dim*dim*i+dim*n+p),vwH);
                            }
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
                            for (int q=0; q<dim; q++)
                            {
                                tmp1((dim*dim*i+dim*j+k),vwH) += tmp2((dim*dim*i+dim*j+p),vwH)*chi_geo(q,p)*chi(k,q);
                            }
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
                        for (int q=0; q<dim; q++)
                        {
                            tmp3(i,n,p) += F(i,q)*F_geo(q,m)*M(m,n,p);
                        }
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
                        for (int q=0; q<dim; q++)
                        {
                            for (int k=0; k<dim; k++)
                            {
                                tmp4(i,j,k) += F(j,q)*F_geo(q,n)*tmp3(i,n,p)*chi_geo(k,p);
                            }
                        }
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
                        for (int r=0; r<dim; r++)
                        {
                            tmp5((j*dim+m),vwH) += F(j,r)*F_geo(r,q)*dSSdphi((dim*q+m),vwH);
                        }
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
                        for (int r=0; r<dim; r++)
                        {
                            tmp6((j*dim+i),vwH) += tmp5((dim*j+m),vwH)*F_geo(r,m)*F(i,r);
                        }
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

// Applies a hybrid total/updated lagrangian scheme by stepping, solving, and updating the mesh locations
// Constitutive relations are defined in the reference configuration (total lagrangian)
void SolveHybridLagrangian(const int steps, const mfem::BlockVector& b, mfem::BlockVector& x);

void CNS::SolveHybridLagrangian(const int steps, const mfem::BlockVector& b, mfem::BlockVector& x)
{
    auto* cbnf = dynamic_cast<const CBNF*>(oper);
    cbnf->SetMode(true); // Tells the cbnf to use the hybrid lagrangian integrators
    auto ess_bcs = cbnf->GetEssentialBoundaryConditions();
    auto fespaces = cbnf->GetFiniteElementSpaces();

    int n_attrs = fespaces[0]->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs);
    mfem::Array<int> temp_vdofs;
    double factor;

    mfem::BlockVector x_inc = x;
    x = 0.;

    // Each increment corresponds to the same linear change in essential boundary condition values
    for (int j=0; j<fespaces.Size(); j++)
    {
        for (int k=0; k<ess_bcs.size(); k++)
        {
            if (ess_bcs[k].GetFiniteElementSpace() == j)
            {
                bdr_attrs = 0;
                bdr_attrs[ess_bcs[k].GetBoundaryAttribute()] = 1;
                fespaces[j]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, ess_bcs[k].GetComponent());
                factor = 1./static_cast<double>(steps);
                
                // Set the value(s) of the essential boundary condition
                if (ess_bcs[k].IsConstantOnBoundaryAttribute()) 
                {x_inc.GetBlock(j).SetSubVector(temp_vdofs, ess_bcs[k].GetValue());}
                else 
                {cbnf->EvalEssentialBoundaryConditionFunc(ess_bcs[k], temp_vdofs, x_inc, factor);}
            }
        }
    }

    for (int i=0; i<steps; i++)
    {
        mfem::out << "solving step " << (i+1.) << " out of " << steps << "\n";
        Mult(b, x_inc);
        cbnf->UpdateMesh(x_inc);
        x += x_inc;
    }
}

// Data for using hybrid updated/total lagrangian scheme
mutable bool hybrid_ = false;
mutable mfem::Vector F_geo_;
mutable mfem::Vector chi_geo_;

void UpdateDeformationGradients(mfem::BlockVector& x) const;

// Used to update mesh nodes locations in hybrid total/updated lagrangian scheme
// Note that this mesh also modifies the stored solution
void UpdateMesh(mfem::BlockVector& x) const;

// If true, uses hybrid total/udpated lagrangian integrator functions. 
// If false, uses standard total lagrangian integrator functions.
void SetMode(const bool hybrid) const;

void CBNF::UpdateDeformationGradients(mfem::BlockVector& x) const 
{
    MFEM_VERIFY(hybrid_, "Attemped to updated deformation gradients while not using hybrid"
                "total/updated lagrangian scheme.");
    MFEM_VERIFY(fes.Size() == 2, "Only u and phi finite element spaces should be set.");
    
    mfem::Vector N_phi;
    mfem::DenseMatrix dNdeta_u, dNdx_u, Gradu, phi;
    mfem::DenseMatrix F_updt, chi_updt, F_geo, chi_geo, F_total, chi_total;
    mfem::Array<const mfem::FiniteElement*> el(fes.Size());
    mfem::Array<mfem::Vector*> el_x(fes.Size());
    mfem::Array<mfem::Array<int>*> vdofs(fes.Size());
    mfem::ElementTransformation* T;
    mfem::Array<mfem::DofTransformation*> doftrans(fes.Size()); 
    doftrans = nullptr;

    int dim = fes[0]->GetMesh()->SpaceDimension();
    int data_offset = 0; // Offset index for F_geo_ and chi_geo_
    int el_idx; // Element data index for F_geo_ and chi_geo_

    Gradu.SetSize(dim,dim);
    phi.SetSize(dim,dim);
    F_updt.SetSize(dim,dim);
    chi_updt.SetSize(dim,dim);
    F_geo.SetSize(dim,dim);
    chi_geo.SetSize(dim,dim);
    F_total.SetSize(dim,dim);
    chi_total.SetSize(dim,dim);

    for (int s=0; s<fes.Size(); s++)
    {
        el_x[s] = new mfem::Vector();
        vdofs[s] = new mfem::Array<int>;
    }

    for (int i=0; i<fes[0]->GetNE(); i++)
    {
        for (int s=0; s<fes.Size(); s++)
        {
            el[s] = fes[s]->GetFE(i);
            doftrans[s] = fes[s]->GetElementVDofs(i, *vdofs[s]);
            x.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            if (doftrans[s]) {doftrans[s]->InvTransformPrimal(*el_x[s]);}
        }
        
        int dof_u = el[0]->GetDof();
        int dof_phi = el[1]->GetDof();
        
        N_phi.SetSize(dof_phi);
        dNdeta_u.SetSize(dof_u, dim);
        dNdx_u.SetSize(dof_u, dim);

        int order = (el[0]->GetOrder() >= el[1]->GetOrder()) ? el[0]->GetOrder() : el[1]->GetOrder();
        const mfem::IntegrationRule *ir= &mfem::IntRules.Get(el[0]->GetGeomType(), 3*order);

        T = fes[0]->GetElementTransformation(i);

        for (int j=0; j<ir->GetNPoints(); j++)
        {
            const mfem::IntegrationPoint &int_point = ir->IntPoint(j);
            T->SetIntPoint(&int_point);
            el[0]->CalcDShape(int_point, dNdeta_u);
            mfem::Mult(dNdeta_u, T->InverseJacobian(), dNdx_u);
            el[1]->CalcShape(int_point, N_phi);

            // Compute the gradients and deformation tensors
            Gradu = 0.;
            phi = 0.;
            for (int k=0; k<dim; k++)
            {
                for (int m=0; m<dim; m++)
                {
                    el_idx = dim*dim*j + dim*k + m;
                    for (int C=0; C<dof_u; C++)
                    {
                        Gradu(k,m) += dNdx_u(C,m)*(*el_x[0])[k*dof_u+C];
                    }
                    F_updt(k,m) = Gradu(k,m) + static_cast<double>(k==m);
                    F_geo(k,m) = F_geo_[data_offset+el_idx];

                    for (int D=0; D<dof_phi; D++)
                    {
                        phi(k,m) += N_phi(D)*(*el_x[1])[(dim*k+m)*dof_phi+D];
                    }
                    chi_updt(k,m) = phi(k,m) + static_cast<double>(k==m);
                    chi_geo(k,m) = chi_geo_[data_offset+el_idx];
                }
            }

            mfem::Mult(F_updt, F_geo, F_total);
            mfem::Mult(chi_updt, chi_geo, chi_total);

            for (int n=0; n<dim; n++)
            {
                for (int p=0; p<dim; p++)
                {
                    el_idx = dim*dim*j + dim*n + p;
                    F_geo_[data_offset+el_idx] = F_total(n,p);
                    chi_geo_[data_offset+el_idx] = chi_total(n,p);
                }
            }
        }
        data_offset += dim*dim*ir->GetNPoints();
    }

    for (int s=0; s<fes.Size(); s++)
    {
        delete el_x[s];
        delete vdofs[s];
    }
}


void CBNF::UpdateMesh(mfem::BlockVector& x) const
{
    // Assumed that the displacement finite element space is first (fes[0])
    mfem::Mesh* mesh = fes[0]->GetMesh();
    const int dim = mesh->SpaceDimension();
    MFEM_VERIFY(fes[0]->GetVDim() == dim, "Dimension mismatch with finite element space.");

    mfem::GridFunction u;
    u.MakeRef(fes[0], x.GetBlock(0), 0);

    mfem::VectorGridFunctionCoefficient u_coeff(&u);
    
    mfem::H1_FECollection aux_ec(1, dim, mfem::BasisType::GaussLobatto);
    mfem::FiniteElementSpace aux_space(mesh, &aux_ec, dim);

    mfem::GridFunction aux_gf(&aux_space);
    aux_gf.ProjectCoefficient(u_coeff);

    mesh->MoveVertices(aux_gf);

    UpdateDeformationGradients(x);
}

void CBNF::SetMode(const bool hybrid) const
{
    hybrid_ = hybrid;

    if (hybrid)
    {
        // Compute the total number of entries required to store the deformation gradient
        // at every integration point corresponding to the geometry
        mfem::Array<const mfem::FiniteElement *> el(2); // Assumes only 2 finite element spaces are used 
        int total_int_points = 0;

        for (int i=0; i<fes[0]->GetNE(); i++)
        {
            // Micromorphic integrators use the same integration rule for both F and chi
            for (int s=0; s<2; s++) {el[s] = fes[s]->GetFE(i);}
            int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
            total_int_points += mfem::IntRules.Get(el[0]->GetGeomType(), 3*order).GetNPoints();
        }

        int dim = fes[0]->GetMesh()->SpaceDimension();
        F_geo_.SetSize(dim*dim*total_int_points);
        chi_geo_.SetSize(dim*dim*total_int_points);

        for (int i=0; i<total_int_points; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for (int k=0; k<dim; k++)
                {
                    if (j == k)
                    {
                        F_geo_[i*dim*dim+j*dim+k] = 1.;
                        chi_geo_[i*dim*dim+j*dim+k] = 1.;
                    }
                    else
                    {
                        F_geo_[i*dim*dim+j*dim+k] = 0.;
                        chi_geo_[i*dim*dim+j*dim+k] = 0.;
                    }
                }
            }
        }
    }
}

// Below is pieced together from the CBNF::Mult() function

mfem::Array<mfem::Vector*> el_def_data(fes.Size());
mfem::Array<const mfem::Vector*> el_def_data_const(fes.Size());


if (hybrid_) {el_def_data_const[s] = el_def_data[s] = new mfem::Vector();}

if (hybrid_) 
{
    int order = std::max(fe[0]->GetOrder(), fe[1]->GetOrder());
    int num_points = mfem::IntRules.Get(fe[0]->GetGeomType(), 3*order).GetNPoints(); 

    el_def_data[0]->SetSize(num_points*dim*dim);
    el_def_data[1]->SetSize(num_points*dim*dim);

    for (int j=0; j<num_points; j++)
    {
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                el_data_idx = j*dim*dim + k*dim + m;
                (*el_def_data[0])[el_data_idx] = F_geo_[data_start+el_data_idx];
                (*el_def_data[1])[el_data_idx] = chi_geo_[data_start+el_data_idx];
            }
        }
    }

    fdmi->AssembleHybridElementVector(fe, *T, el_x_const, el_def_data_const, el_y);
    data_start += dim*dim*num_points;
}

if (hybrid_) {delete el_def_data[s];}

// Below is pieced together from CBNF::AssembleElementGrad

mfem::Array<mfem::Vector*> el_def_data(fes.Size());
mfem::Array<const mfem::Vector*> el_def_data_const(fes.Size());


if (hybrid_) {el_def_data_const[i] = el_def_data[i] = new mfem::Vector();}


if (hybrid_) 
{
    int order = std::max(fe[0]->GetOrder(), fe[1]->GetOrder());
    int num_points = mfem::IntRules.Get(fe[0]->GetGeomType(), 3*order).GetNPoints(); 

    el_def_data[0]->SetSize(num_points*dim*dim);
    el_def_data[1]->SetSize(num_points*dim*dim);

    for (int j=0; j<num_points; j++)
    {
        for (int k=0; k<dim; k++)
        {
            for (int m=0; m<dim; m++)
            {
                el_data_idx = j*dim*dim + k*dim + m;
                (*el_def_data[0])[el_data_idx] = F_geo_[data_start+el_data_idx];
                (*el_def_data[1])[el_data_idx] = chi_geo_[data_start+el_data_idx];
            }
        }
    }

    fdmi->AssembleHybridElementGrad(fe, *T, el_x_const, el_def_data_const, elmats);
    data_start += dim*dim*num_points;
}

if (hybrid_) {delete el_def_data[i];}

// From CustomNewtonSolver::SolveSteppedLagrangian

cbnf->SetMode(false); // Tells the cbnf to use the total lagrangian integrators
