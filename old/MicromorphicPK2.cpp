
class FDMicromorphicPK2TractionIntegrator : public FDMicromorphicTractionIntegrator
{
    private:

        // Additional matrices and vectors used to transform the PK2 tractions
        mfem::DenseMatrix F_, chi_, dNdx_u_;
        mfem::Vector tmp1_, tmp2_;

        void ComputeForceTractionResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            const mfem::Vector& u_fun, mfem::Vector& el_trac_vec);

        void ComputeDoubleTractionResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                            mfem::ElementTransformation& Tr, 
                                            const mfem::Array<const mfem::Vector*>& elfun, 
                                            mfem::Vector& el_dub_trac_vec);
        
        void ComputeForceTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elgradmat);

        void ComputeForceTractionuGradient(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::DenseMatrix& elgradmat);

        void ComputeDoubleTractionuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            mfem::DenseMatrix& elgradmat);
        
        void ComputeDoubleTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                mfem::DenseMatrix& elgradmat);
    
    public:

        FDMicromorphicPK2TractionIntegrator() {}
        
        // Assemble the total lagrangian PK2 traction residuals
        void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec) override;

        // Assemble the total lagrangian PK2 traction gradients 
        void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

using FDMPK2TI = FDMicromorphicPK2TractionIntegrator;

void FDMPK2TI::ComputeForceTractionResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            const mfem::Vector& u_fun, mfem::Vector& el_trac_vec)
{
    int I; // Aux index
    int dof_u = el.GetDof();
    int dim = Tr.GetSpaceDim();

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
        el.CalcPhysDShape(Tr, dNdx_u_); // Required to get non-zero derivatives for boundary elements
        
        // Compute PK2 traction vector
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

        //std::cout << F_(0,0) << " " << F_(0,1) << " " << F_(1,0) << " " << F_(1,1) << std::endl;
 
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

void FDMPK2TI::ComputeDoubleTractionResidual(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            mfem::Vector& el_dub_trac_vec)
{
    int I; // Aux index
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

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
        el[0]->CalcPhysDShape(Tr, dNdx_u_); // Required to get non-zero derivatives for boundary elements
        el[1]->CalcShape(int_point, N_phi_);
        
        // Compute PK2 double traction vector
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
                    tmp1_[dim*n+j] += chi_(j,p) * DT_vec_[dim*n+p];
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
                    tmp2_[dim*i+j] += F_(i,n) * tmp1_[dim*n+j];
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
                    el_dub_trac_vec[I] -= N_phi_[B] * tmp2_[dim*i+j];
                }
            }
        }
    }
}

void FDMPK2TI::ComputeForceTractionuGradient(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux indices
    int dof_u = el.GetDof();
    int dim = Tr.GetSpaceDim();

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
        el.CalcPhysDShape(Tr, dNdx_u_); // Required to get non-zero derivatives for boundary elements
        
        // Compute PK2 traction vector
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

void FDMPK2TI::ComputeForceTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elgradmat)
{
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();
    elgradmat.SetSize(dof_u*dim, dof_phi*dim*dim);
    elgradmat = 0.;
}

void FDMPK2TI::ComputeDoubleTractionuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            mfem::DenseMatrix& elgradmat)
{
    int I, J; // Aux indices
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

    dNdx_u_.SetSize(dof_u, dim);
    N_phi_.SetSize(dof_phi);
    DT_vec_.SetSize(dim*dim);
    tmp1_.SetSize(dim*dim);
    chi_.SetSize(dim);
    elgradmat.SetSize(dof_phi*dim*dim, dof_u*dim);
    
    elgradmat = 0.;
    if (DT_ == nullptr) {return;} // return with null matrix if DT_ is not set

    int order = std::max(el[0]->GetOrder(), el[1]->GetOrder());
    const mfem::IntegrationRule* ir = &mfem::IntRules.Get(el[1]->GetGeomType(), 2*order);

    for (int ip=0; ip<ir->GetNPoints(); ip++)
    {
        const mfem::IntegrationPoint &int_point = ir->IntPoint(ip);
        Tr.SetIntPoint(&int_point);
        el[0]->CalcPhysDShape(Tr, dNdx_u_); // Required to get non-zero derivatives for boundary elements
        el[1]->CalcShape(int_point, N_phi_);
        
        // Compute PK2 double traction vector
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

void FDMPK2TI::ComputeDoubleTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                mfem::DenseMatrix& elgradmat)
{
    int I, J; 
    int dof_u = el[0]->GetDof();
    int dof_phi = el[1]->GetDof();
    int dim = Tr.GetSpaceDim();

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
        el[0]->CalcPhysDShape(Tr, dNdx_u_); // Required to get non-zero derivatives for boundary elements
        el[1]->CalcShape(int_point, N_phi_);
        
        // Compute PK2 double traction vector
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

void FDMPK2TI::AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec)
{
    ComputeForceTractionResidual(*el[0], Tr, *elfun[0], *elvec[0]);
    ComputeDoubleTractionResidual(el, Tr, elfun, *elvec[1]);
}

void FDMPK2TI::AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats)
{ 
    ComputeForceTractionuGradient(*el[0], Tr, *elmats(0,0));
    ComputeForceTractionphiGradient(el, Tr, *elmats(0,1));
    ComputeDoubleTractionuGradient(el, Tr, elfun, *elmats(1,0));
    ComputeDoubleTractionphiGradient(el, Tr, elfun, *elmats(1,1));
}


TEST_CASE("PK2 Micromorphic Traction Gradient Matrix Finite-Difference Verification")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";      
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<mfem::FiniteElementSpace*> fespaces(2);
    fespaces[0] = &u_space;
    fespaces[1] = &phi_space;

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;
    
    double delta = 0.1; // Square is stretched by delta in all directions
    auto nodes = u_space.GetFE(0)->GetNodes(); // Mesh is comprised of single square
    int num_nodes = nodes.Size();
    for (int i=0; i<num_nodes; i++)
    {
        mfem::IntegrationPoint ip = nodes.IntPoint(i);
        x.GetBlock(0)[i] = ip.x*delta;
        x.GetBlock(0)[i+num_nodes] = ip.y*delta;
    }

    x.SyncToBlocks();
    x.SyncFromBlocks();

    auto y1 = mfem::BlockVector(block_offsets);
    y1 = 0.;
    y1.SyncToBlocks();
    y1.SyncFromBlocks();

    auto y2 = mfem::BlockVector(block_offsets);
    y2 = 0.;
    y2.SyncToBlocks();
    y2.SyncFromBlocks();

    auto FDMPK2TI = new FDMicromorphicPK2TractionIntegrator();

    auto T = mfem::VectorConstantCoefficient(mfem::Vector({1., 2.}));
    FDMPK2TI->SetTractionCoefficient(&T, 0, false);

    auto DT = mfem::VectorConstantCoefficient(mfem::Vector({0.1, 0.2, 0.3, 0.4}));
    FDMPK2TI->SetTractionCoefficient(&DT, 1, false);

    auto right_edge = mfem::Array<int>({0, 1, 0, 0});

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddBoundaryIntegrator(FDMPK2TI, right_edge); // Takes ownership of pointer
    B.Mult(x, y1); // y1 is the residual for the solution vector

    // Approximate gradient using finite differences
    auto fd_grad = mfem::DenseMatrix(block_offsets[2], block_offsets[2]);
    double diff = 1e-8; 

    for (int j=0; j<block_offsets[2]; j++)
    {
        x[j] += diff;
        B.Mult(x, y2);
        x[j] -= diff;

        for (int i=0; i<block_offsets[2]; i++)
        {
            fd_grad(i,j) = (y2[i] - y1[i])/diff;
        }
    }

    mfem::Operator& grad = B.GetGradient(x); // Gradient from analytical method
    mfem::SparseMatrix& sparse_grad = dynamic_cast<mfem::SparseMatrix&>(grad);
    mfem::DenseMatrix dense_grad;
    sparse_grad.ToDenseMatrix(dense_grad);

    double error, max_error = 0.;
    int I, J;
    for (int i=0; i<fd_grad.Height(); i++)
    {
        for (int j=0; j<fd_grad.Width(); j++)
        {
            error = std::abs(dense_grad(i,j) - fd_grad(i,j));
            if (error > max_error) 
            {   
                max_error = error;
                I = i;
                J = j;
            }
        }
    }
    
    REQUIRE_THAT(max_error/std::abs(fd_grad(I,J)), Catch::Matchers::WithinAbs(0., 1e-6));
}

TEST_CASE("PK2 Micromorphic Traction Integrator Residual Verification")
{
    std::string MeshFile = "../../tests/meshes/SingleUnitQuad.msh";      
    mfem::Mesh mesh = mfem::Mesh(MeshFile.c_str(), 1, 1);
    int dim = mesh.Dimension();

    auto u_ec = mfem::H1_FECollection(2, dim, mfem::BasisType::GaussLobatto); 
    auto u_space = mfem::FiniteElementSpace(&mesh, &u_ec, dim);

    auto phi_ec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto phi_space = mfem::FiniteElementSpace(&mesh, &phi_ec, dim*dim);

    mfem::Array<mfem::FiniteElementSpace*> fespaces(2);
    fespaces[0] = &u_space;
    fespaces[1] = &phi_space;

    mfem::Array<int> block_offsets(3); 
    block_offsets[0] = 0;
    block_offsets[1] = u_space.GetVSize();
    block_offsets[2] = phi_space.GetVSize();
    block_offsets.PartialSum();

    auto x = mfem::BlockVector(block_offsets);
    x = 0.;

    auto r = mfem::BlockVector(block_offsets);
    r = 0.;

    double delta = 0.1; // Square is stretched by delta in all directions
    auto nodes = u_space.GetFE(0)->GetNodes(); // Mesh is comprised of single square
    int num_nodes = nodes.Size();
    for (int i=0; i<num_nodes; i++)
    {
        mfem::IntegrationPoint ip = nodes.IntPoint(i);
        x.GetBlock(0)[i] = -ip.x*delta;
        x.GetBlock(0)[i+num_nodes] = ip.y*delta;
    }

    auto FDMPK2TI = new FDMicromorphicPK2TractionIntegrator();

    auto T = mfem::VectorConstantCoefficient(mfem::Vector({1., 2.}));
    FDMPK2TI->SetTractionCoefficient(&T, 0, false);

    auto DT = mfem::VectorConstantCoefficient(mfem::Vector({0.1, 0.2, 0.3, 0.4}));
    FDMPK2TI->SetTractionCoefficient(&DT, 1, false);

    auto right_edge = mfem::Array<int>({0, 1, 0, 0});

    auto B = CustomBlockNonlinearForm(fespaces);
    B.AddBoundaryIntegrator(FDMPK2TI, right_edge); // Takes ownership of integrator pointer
    B.Mult(x, r);

}

