#include "BoundaryCondition.hpp"

void BC::VerifyAndSetInputs(const int bdr_attr, const int comp)
{
    MFEM_VERIFY(bdr_attr >= 1, "Boundary attribute must be >= 1 in MFEM.");
    MFEM_VERIFY(comp >= -1, "Component must be >= -1.");
    
    bdr_attr_ = bdr_attr;
    comp_ = comp;
}

const double BC::GetValue() const 
{
    if (bc_type_ == BCType::Constant || bc_type_ == BCType::Point) {return val_;}
    else {MFEM_ABORT("Value requested for function boundary condition.");}
}

BCFunction BC::GetFunction() const 
{
    if (bc_type_ == BCType::Function) {return val_func_;}
    else {MFEM_ABORT("Function requested for constant boundary condition.");}
}

const mfem::Vector& EssentialBC::GetLocation() const
{
    if (bc_type_ == BCType::Point) {return loc_;}
    else {MFEM_ABORT("Location requested for non-point essential boundary condition.");}
}

const mfem::GridFunction& EssentialBC::GetGridFunction() const
{
    if (bc_type_ == BCType::Grid) {return *gf_;}
    else {MFEM_ABORT("GridFunction requested for non-GridFunction essential boundary condition.");}
}

DisplacementBC::DisplacementBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

DisplacementBC::DisplacementBC(const int bdr_attr, BCFunction val_func)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

DisplacementBC::DisplacementBC(const mfem::Vector& coords, const double val, const int comp)
{
    MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be 2-D or 3-D");
    MFEM_VERIFY(comp >= -1, "Essential boundary condition component must be >= -1.");

    fespace_ = 0;
    bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
    comp_ = comp;
    loc_ = coords;
    val_ = val;
    bc_type_ = BCType::Point;
}

using MDGBC = MicroDisplacementGradientBC;

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, BCFunction val_func)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

MDGBC::MicroDisplacementGradientBC(const mfem::Vector& coords, const double val, const int comp)
{
    MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be dimension 2 or 3");
    MFEM_VERIFY(comp >= -1, "Essential boundary condition component must be >= -1.");

    fespace_ = 1;
    bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
    comp_ = comp;
    loc_ = coords;
    val_ = val;
    bc_type_ = BCType::Point;
}

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, const mfem::GridFunction& phi)
{
    fespace_ = 1;
    bdr_attr_ = bdr_attr;
    VerifyAndSetInputs(bdr_attr, -1);
    val_ = 0.;
    gf_ = &phi;
    bc_type_ = BCType::Grid;
}

CauchyTractionBC::CauchyTractionBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

CauchyTractionBC::CauchyTractionBC(const int bdr_attr, BCFunction val_func) 
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

DoubleTractionBC::DoubleTractionBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

DoubleTractionBC::DoubleTractionBC(const int bdr_attr, BCFunction val_func) 
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

void SaveH1DisplacementGradient(const mfem::GridFunction& grad_u, const std::string& grad_u_result_file)
{
    auto mesh = grad_u.FESpace()->GetMesh();
    const int dim = grad_u.FESpace()->GetMesh()->SpaceDimension();

    auto fec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto fespace = mfem::FiniteElementSpace(mesh, &fec, dim*dim);

    auto grad_u_H1 = mfem::GridFunction(&fespace);
    grad_u_H1.ProjectGridFunction(grad_u);

    std::ofstream file(grad_u_result_file);
    for (int i=0; i<grad_u_H1.Size(); i++)
    {
        file << grad_u_H1[i] << ", \n";
    }
    file.close();
}

void ReadH1DisplacementGradient(const std::string& grad_u_result_file, mfem::GridFunction& grad_u)
{
    std::ifstream file(grad_u_result_file);
    std::string line;
    int line_count = 0, i = 0;

    while (std::getline(file, line)) {line_count++;}
    MFEM_VERIFY(grad_u.Size() == line_count, "GridFunction and file must have same number of entries.");

    file.clear();
    file.seekg(0, std::ios::beg);

    while (std::getline(file, line))
    {
        grad_u[i] = std::stod(line);
        i++;
    }
}

void CalcEringenMinHelmholtzPhi(const mfem::GridFunction& grad_u, mfem::GridFunction& phi)
{
    MFEM_VERIFY(grad_u.Size() == phi.Size(), "GridFunctions must be the same size");

    const int dim = grad_u.FESpace()->GetMesh()->SpaceDimension();
    const int num_nodes = grad_u.Size()/(dim*dim);

    mfem::DenseMatrix grad_u_mat(dim), tmp1(dim), phi_mat(dim);

    for (int i=0; i<num_nodes; i++)
    {
        for (int j=0; j<dim; j++)
        {
            for (int k=0; k<dim; k++)
            {
                grad_u_mat(j,k) = grad_u[i+num_nodes*(j*dim+k)];
                tmp1(k,j) = grad_u[i+num_nodes*(j*dim+k)]; // Transposed
            }
            tmp1(j,j) += 1.;
        }

        tmp1.Invert();
        mfem::MultABt(tmp1, grad_u_mat, phi_mat);
        phi_mat *= -1.;

        for (int j=0; j<dim; j++)
        {
            for (int k=0; k<dim; k++)
            {
                phi[i+num_nodes*(j*dim+k)] = phi_mat(j,k);
            }
        }
    }
}

void CalcPhysicalMinHelmholtzPhi(const Material& material, const mfem::GridFunction& grad_u, 
                                    mfem::GridFunction& phi)
{
    auto kappa = dynamic_cast<mfem::ConstantCoefficient*>(material.GetMatProp("kappa"));
    auto nu = dynamic_cast<mfem::ConstantCoefficient*>(material.GetMatProp("nu"));

    const double ratio = kappa->constant / (nu->constant + kappa->constant);
    const double transpose_ratio = nu->constant / (nu->constant + kappa->constant);
    
    MFEM_VERIFY(grad_u.Size() == phi.Size(), "GridFunctions must be the same size");

    const int dim = grad_u.FESpace()->GetMesh()->SpaceDimension();
    const int num_nodes = grad_u.Size()/(dim*dim);

    mfem::DenseMatrix gu(dim);

    for (int node=0; node<num_nodes; node++)
    {
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                gu(i,j) = grad_u[node+num_nodes*(i*dim+j)];
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                phi[node+num_nodes*(i*dim+j)] = ratio*gu(i,j) + transpose_ratio*gu(j,i);
            }
        }
    }
}

void GetBoundaryVDofs(const mfem::Array<int>& bdr_attrs, mfem::FiniteElementSpace* fespace, 
                        mfem::Array<int>& bdr_vdofs)
{   
    mfem::Array<int> attr_mrkr(fespace->GetMesh()->bdr_attributes.Max());
    attr_mrkr = 0;
    for (int i=0; i<bdr_attrs.Size(); i++)
    {
        attr_mrkr[bdr_attrs[i]-1] = 1;
    }
    fespace->GetEssentialTrueDofs(attr_mrkr, bdr_vdofs);
    bdr_vdofs.Sort();
}

void AssembleConstraintMatrix(const mfem::Array<int>& bdr_attrs, mfem::FiniteElementSpace* u_space,
                                mfem::FiniteElementSpace* phi_space, mfem::SparseMatrix& c_mat)
{
    // Get the boundary dof list and nodal conectivity information
    // Note that the equation ordering is dictated by gbl_bdr_phi_vdofs when sorted
    mfem::Array<int> gbl_bdr_u_vdofs, gbl_bdr_phi_vdofs;
    GetBoundaryVDofs(bdr_attrs, u_space, gbl_bdr_u_vdofs);
    GetBoundaryVDofs(bdr_attrs, phi_space, gbl_bdr_phi_vdofs);
    
    const int dim = u_space->GetMesh()->SpaceDimension();

    // Determine the number of elements that exist on the boundary to minimize searching later
    // Loop is done in u_space as there are likely less u_vdofs
    mfem::Array<int> tmp_vdofs, el_bdr_idxs;
    el_bdr_idxs.SetSize(0);
    for (int i=0; i<u_space->GetNE(); i++)
    {
        const int tmp_dof = u_space->GetFE(i)->GetDof();
        tmp_vdofs.SetSize(dim*tmp_dof);
        u_space->GetElementVDofs(i, tmp_vdofs);

        bool on_bdr = false;
        for (int j=0; j<tmp_vdofs.Size(); j++)
        {
            for (int k=0; k<gbl_bdr_u_vdofs.Size(); k++)
            {
                if (tmp_vdofs[j] == gbl_bdr_u_vdofs[k])
                {
                    el_bdr_idxs.Append(i);
                    on_bdr = true;
                    break;
                }
            }
            if (on_bdr) {break;}
        }
    }

    // Initialize constraint matrix
    c_mat = mfem::SparseMatrix(gbl_bdr_phi_vdofs.Size(), u_space->GetVSize()+phi_space->GetVSize());
    c_mat = 0.;

    // Initialize variables
    mfem::DenseMatrix dNdeta, dNdx;
    mfem::Array<int> u_vdofs, phi_vdofs, bdr_phi_vdof_idxs, micro_conn;
    mfem::Vector stiffness_terms;

    // Can probably change to loop over less indices later
    for(int q=0; q<el_bdr_idxs.Size(); q++)
    {   
        // Setup micro finite element space variables
        const mfem::FiniteElement *FE_phi = phi_space->GetFE(el_bdr_idxs[q]);
        const int phi_dof = FE_phi->GetDof();
        phi_vdofs.SetSize(dim*dim*phi_dof);
        phi_space->GetElementVDofs(el_bdr_idxs[q], phi_vdofs); // Not sorted
        bdr_phi_vdof_idxs.SetSize(0);

        // Collect indices in the micro displacment gradient space on the boundary
        for (int i=0; i<dim; i++)
        {   
            for (int j=0; j<dim; j++)
            {
                for (int k=0; k<phi_dof; k++)
                {
                    for (int m=0; m<gbl_bdr_phi_vdofs.Size(); m++)
                    {
                        if (phi_vdofs[i*phi_dof*dim+j*phi_dof+k] == gbl_bdr_phi_vdofs[m])
                        {
                            bdr_phi_vdof_idxs.Append(m);
                            break;
                        }
                    }
                }
            }
        }

        // Get information from the macro finite element space and set variables accordingly
        const mfem::FiniteElement *FE = u_space->GetFE(el_bdr_idxs[q]);
        const int dof = FE->GetDof();
        dNdeta.SetSize(dof, dim);
        dNdx.SetSize(dof, dim);
        u_vdofs.SetSize(dim*dof); 
        u_space->GetElementVDofs(el_bdr_idxs[q], u_vdofs); // Not sorted

        // Determine the conectivity for the boundary nodes in micro space
        micro_conn.SetSize(bdr_phi_vdof_idxs.Size());
        micro_conn = 0;
        for (int i=0; i<micro_conn.Size(); i++)
        {
            const int target_dof = gbl_bdr_phi_vdofs[bdr_phi_vdof_idxs[i]];
            for (int j=0; j<el_bdr_idxs.Size(); j++)
            {
                const int tmp_dof = phi_space->GetFE(el_bdr_idxs[j])->GetDof();
                tmp_vdofs.SetSize(dim*dim*tmp_dof);
                phi_space->GetElementVDofs(el_bdr_idxs[j], tmp_vdofs);

                for (int k=0; k<tmp_vdofs.Size(); k++)
                {
                    if (target_dof == tmp_vdofs[k])
                    {
                        micro_conn[i] += 1;
                    }
                } 
            }
        }

        // Set integration rule and get transformation for the element
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        auto Tr = u_space->GetElementTransformation(el_bdr_idxs[q]);

        // Compute the stiffness terms (macro finite element space!)
        stiffness_terms.SetSize(dim*dof);
        stiffness_terms = 0.;
        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            // stiffness_terms are ordered (all) dN/dx, dN/dy, dN/dz
            for(int i=0; i<dim; i++)
            {
                for (int j=0; j<dof; j++)
                {
                    stiffness_terms[i*dof+j] += int_point.weight * dNdx(j, i);
                }
            }
        }

        const int n = bdr_phi_vdof_idxs.Size()/(dim*dim);
        int eq_no, conn_factor;

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                for(int k=0; k<n; k++)
                {
                    eq_no = bdr_phi_vdof_idxs[i*n*dim+j*n+k];
                    conn_factor = micro_conn[i*n*dim+j*n+k];
                    for (int m=0; m<dof; m++)
                    {
                        c_mat.Add(eq_no, u_vdofs[i*dof+m], stiffness_terms[j*dof+m]/conn_factor);
                    }
                    c_mat.Set(eq_no, u_space->GetVSize()+gbl_bdr_phi_vdofs[eq_no], -1.);
                }
            }
        }
    }
    c_mat.Finalize();
}   

const double EstimateConstraintError(GlobalStaticCondensation &cond_sys)
{
    mfem::Vector solved_rhs(cond_sys.GetConstraintMatrix().Height());
    cond_sys.GetConstraintMatrix().Mult(cond_sys.GetSolutionVector(), solved_rhs);
    double error = 0.;
    for (int i=0; i<solved_rhs.Size(); i++)
    {
        error += std::abs(cond_sys.GetRightHandSideConstraintVector()[i] - solved_rhs[i]);
    }
    return error;
}
