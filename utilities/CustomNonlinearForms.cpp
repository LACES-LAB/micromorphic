#include "CustomNonlinearForms.hpp"

// Apply an essential boundary condition defined at a point 
// Returns the vdof(s) of the applied boundary essential boundary condition
const mfem::Array<int> ApplyPointEssentialBoundaryCondition(mfem::FiniteElementSpace* fespace, 
                                                            const EssentialBC& bc, 
                                                            mfem::Vector& y, const double factor)
{
    const int dim = fespace->GetMesh()->SpaceDimension();

    mfem::Array<int> vdofs, point_vdofs;
    mfem::DenseMatrix coords;
    bool set = false;
    int vdim, vdof;
    if (bc.GetFiniteElementSpace() == 0) {vdim = dim;}
    else if (bc.GetFiniteElementSpace() == 1) {vdim = dim*dim;}

    for(int el=0; el<fespace->GetNE(); el++)
    {
        const mfem::FiniteElement *FE = fespace->GetFE(el);
        int dof = FE->GetDof();
        
        coords.SetSize(dim, dof);
        coords = 0.;
        
        mfem::ElementTransformation *Tr = fespace->GetElementTransformation(el);
        const mfem::IntegrationRule nodes = FE->GetNodes(); 
        Tr->Transform(nodes, coords);
        
        for (int i=0; i<dof; i++)
        {
            int count = 0;
            for (int j=0; j<dim; j++)
            {
                if (std::abs(coords(j,i) - bc.GetLocation()[j]) < 1e-8) {count++;}
            }

            if (count == dim)
            {
                vdofs.SetSize(vdim*dof);
                fespace->GetElementVDofs(el, vdofs);

                if (bc.GetComponent() == -1)
                {
                    for (int k=0; k<vdim; k++)
                    {
                        vdof = vdofs[i+dof*k];
                        point_vdofs.Append(vdof);
                        y[vdof] = factor*bc.GetValue();
                    }
                }
                else
                {
                    vdof = vdofs[i+dof*bc.GetComponent()];
                    point_vdofs.Append(vdof);
                    y[vdof] = factor*bc.GetValue();
                }
                set = true;
                break;
            }
        }
        if (set) {break;}
    }
    return std::move(point_vdofs);
}

using CNF = CustomNonlinearForm;

void CNF::SetEssentialBoundaryConditions(const std::vector<std::unique_ptr<DisplacementBC>>& ess_bcs, 
                                            mfem::Vector& b, mfem::Vector& x)
{
    // Check to make sure essential and traction boundary conditions are not being applied to the same DOF
    if (tr_bcs_ != nullptr)
    {
        bool same_space, same_bdr_attr, same_comp;
        for (int i=0; i<ess_bcs.size(); i++)
        {
            for (int j=0; j<tr_bcs_->size(); j++)
            {
                same_space = (ess_bcs[i]->GetFiniteElementSpace() == (*tr_bcs_)[j]->GetFiniteElementSpace());
                same_bdr_attr = (ess_bcs[i]->GetBoundaryAttribute() == (*tr_bcs_)[j]->GetBoundaryAttribute());
                same_comp = (ess_bcs[i]->GetComponent() == (*tr_bcs_)[j]->GetComponent());
                MFEM_VERIFY(!(same_space && same_bdr_attr && same_comp), "Attempted to apply essential"
                                "and traction boundary conditions to the same degree of freedom.");
            }
        }
    }

    ess_bcs_ = &ess_bcs;
    UpdateEssentialBoundaryConditions(1., x);
    ess_tdofs_set_ = true; // Now updating will not append vdofs
    
    b.SetSubVector(ess_tdof_list, 0.);
}

void CNF::SetTractionBoundaryConditions(const std::vector<std::unique_ptr<CauchyTractionBC>>& tr_bcs)
{
    // Verify that at least one boundaray integrator is set
    MFEM_VERIFY(bnfi.Size(), "Micromorphic traction boundary integrator must be added to set traction BCs.");

    // Check to make sure essential and traction boundary conditions are not being applied to the same DOF
    if (ess_bcs_ != nullptr)
    {
        bool same_space, same_bdr_attr, same_comp;

        for (int i=0; i<tr_bcs.size(); i++)
        {
            for (int j=0; j<ess_bcs_->size(); j++)
            {
                same_space = (tr_bcs[i]->GetFiniteElementSpace() == (*ess_bcs_)[j]->GetFiniteElementSpace());
                same_bdr_attr = (tr_bcs[i]->GetBoundaryAttribute() == (*ess_bcs_)[j]->GetBoundaryAttribute());
                same_comp = (tr_bcs[i]->GetComponent() == (*ess_bcs_)[j]->GetComponent());
                MFEM_VERIFY(!(same_space && same_bdr_attr && same_comp), "Attempted to apply essential"
                                "and traction boundary conditions to the same degree of freedom.");
            }
        }
    }
    
    tr_bcs_ = &tr_bcs;
    UpdateTractionBoundaryConditions(1.);
}

void CNF::UpdateEssentialBoundaryConditions(const double factor, mfem::Vector& x)
{
    MFEM_VERIFY(ess_bcs_ != nullptr, "Must set essential boundary conditions before updating.");

    const int dim = fes->GetMesh()->SpaceDimension();
    const int n_attrs = fes->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs), temp_vdofs, point_vdofs;
    mfem::GridFunction x_gf;
    mfem::VectorFunctionCoefficient* ess_bc_coeff;

    for (int j=0; j<ess_bcs_->size(); j++)
    {
        switch ((*ess_bcs_)[j]->GetType())
        {
            case BCType::Constant:
                
                // Set constant valued essential BC on a boundary attribute
                bdr_attrs = 0;
                bdr_attrs[(*ess_bcs_)[j]->GetBoundaryAttribute()-1] = 1;
                fes->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, (*ess_bcs_)[j]->GetComponent());
                x.SetSubVector(temp_vdofs, factor*(*ess_bcs_)[j]->GetValue());
                
                if (!ess_tdofs_set_) {ess_tdof_list.Append(temp_vdofs);}
                break;

            case BCType::Function:
                
                // Set a spatial function essential boundary condition on a boundary attribute
                bdr_attrs = 0;
                bdr_attrs[(*ess_bcs_)[j]->GetBoundaryAttribute()-1] = 1;
                fes->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, (*ess_bcs_)[j]->GetComponent());
                
                // Wrap the function as a vector function coefficient and project it
                ess_bc_coeff = new mfem::VectorFunctionCoefficient(dim, (*ess_bcs_)[j]->GetFunction());
                ess_bc_coeff->SetTime(factor); // Use "time" to incrementally apply bc
                x_gf.MakeRef(fes, x, 0);
                x_gf.ProjectBdrCoefficient(*ess_bc_coeff, bdr_attrs);
                delete ess_bc_coeff;

                if (!ess_tdofs_set_) {ess_tdof_list.Append(temp_vdofs);}
                break;

            case BCType::Point:

                // Set constant valued essential BC at a point
                point_vdofs = ApplyPointEssentialBoundaryCondition(fes, *(*ess_bcs_)[j], x, factor);
                
                if (!ess_tdofs_set_) {ess_tdof_list.Append(point_vdofs);}
                break;

            default:
                
                MFEM_ABORT("Invalid essential boundary condition type.");
        }
    }
}

void CNF::UpdateTractionBoundaryConditions(const double factor)
{
    if (tr_bcs_) // Guard if there are no traction BCs applied
    {  
        // Delete the constant coefficients previously set
        for (int i=0; i<trac_coeffs_.Size(); i++) {delete trac_coeffs_[i];}
        trac_coeffs_.SetSize(0); // Required for trac_coeffs_.Size() == bdr_attrs.Size()

        const int dim = fes->GetMesh()->SpaceDimension();
        const int n_attrs = fes->GetMesh()->bdr_attributes.Max();
        auto* cnfi = dynamic_cast<CustomNonlinearFormIntegrator*>(bnfi[0]);

        BCType attr_bc_type;
        
        mfem::PWVectorCoefficient* trac_pw_coeff; // Used to pass the a new coefficient to the integrator
        mfem::VectorFunctionCoefficient* trac_func_coeff;
        mfem::Array<int> bdr_attrs; // List of boundary attributes for both finite element spaces
        
        mfem::Vector const_trac_vals; // Values of the tractions;
        const_trac_vals.SetSize(dim);

        // Coefficient values/functions need to be determined on a per boundary attribute basis
        for (int j=0; j<n_attrs; j++)
        {
            const_trac_vals = 0.;

            // Get the contributions from each traction boundary condition set
            for (int k=0; k<tr_bcs_->size(); k++)
            {
                if ((*tr_bcs_)[k]->GetBoundaryAttribute() == j+1)
                {
                    attr_bc_type = (*tr_bcs_)[k]->GetType();

                    switch (attr_bc_type)
                    {
                        case BCType::Constant:

                            // Get the values for the constant boundary condition
                            if ((*tr_bcs_)[k]->GetComponent() == -1) {const_trac_vals = factor*(*tr_bcs_)[k]->GetValue();}
                            else {const_trac_vals[(*tr_bcs_)[k]->GetComponent()] = factor*(*tr_bcs_)[k]->GetValue();}
                            break;

                        case BCType::Function: // Only one function can be applied to a given boundary attribute
                            
                            trac_func_coeff = new mfem::VectorFunctionCoefficient(dim, (*tr_bcs_)[k]->GetFunction());
                            trac_func_coeff->SetTime(factor);
                            trac_coeffs_.Append(trac_func_coeff);
                            bdr_attrs.Append(j+1);
                            break;
                        
                        default:

                            MFEM_ABORT("Invalid traction boundary condition type.");
                    }            
                }
            }

            // Apply the contributions of all constant traction bcs for this boundary attribute
            if (attr_bc_type == BCType::Constant)
            {
                trac_coeffs_.Append(new mfem::VectorConstantCoefficient(const_trac_vals));
                bdr_attrs.Append(j+1);
            }
        }

        // trac_pw_coeff is deleted by the micromorphic traction integrator
        trac_pw_coeff = new mfem::PWVectorCoefficient(dim, bdr_attrs, trac_coeffs_);
        cnfi->SetTractionCoefficient(trac_pw_coeff, true);
    }
}

CNF::~CustomNonlinearForm()
{
    // Delete traction coefficients and BCType flags
    if (trac_coeffs_.Size())
    {
        for (int i=0; i<trac_coeffs_.Size(); i++)
        {
            delete trac_coeffs_[i];
        }
    }
}

using CBNF = CustomBlockNonlinearForm;

CBNF::CustomBlockNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces)
{
    fes = 0;
    BlockGrad = nullptr;
    GradBlockMat_ = nullptr;
    GradMonoMat_ = nullptr;
    ess_bcs_ = nullptr;
    tr_bcs_ = nullptr;
    SetSpaces(fespaces);
}

mfem::Operator& CBNF::GetGradient(const mfem::Vector &x) const
{
    mfem::BlockVector bx(const_cast<mfem::Vector&>(x), block_trueOffsets);
    const mfem::BlockVector &pbx = Prolongate(bx);

    ComputeGradientBlocked(pbx);

    mfem::Array2D<mfem::SparseMatrix *> mGrads(fes.Size(), fes.Size());
    mGrads = Grads;
    if (needs_prolongation)
    {
        for (int s1 = 0; s1 < fes.Size(); ++s1)
        {
            for (int s2 = 0; s2 < fes.Size(); ++s2)
            {
                delete cGrads(s1, s2);
                cGrads(s1, s2) = RAP(*cP[s1], *Grads(s1, s2), *cP[s2]);
                mGrads(s1, s2) = cGrads(s1, s2);
            }
        }
    }

    for (int s = 0; s < fes.Size(); ++s)
    {
        for (int i = 0; i < ess_tdofs[s]->Size(); ++i)
        {
            for (int j = 0; j < fes.Size(); ++j)
            {
                if (s == j)
                {
                    mGrads(s, s)->EliminateRowCol((*ess_tdofs[s])[i],
                                                    mfem::Matrix::DIAG_ONE);
                }
                else
                {
                    mGrads(s, j)->EliminateRow((*ess_tdofs[s])[i]);
                    mGrads(j, s)->EliminateCol((*ess_tdofs[s])[i]);
                }
            }
        }
    }

    // Modified from the MFEM code to create a single mfem::SparseMatrix
    delete GradBlockMat_;
    GradBlockMat_ = new mfem::BlockMatrix(block_offsets);
    for (int i=0; i<fes.Size(); ++i)
    {
        for (int j=0; j<fes.Size(); ++j)
        {
            GradBlockMat_->SetBlock(i, j, Grads(i, j));
        }
    }
    delete GradMonoMat_;
    GradMonoMat_ = GradBlockMat_->CreateMonolithic();
    GradMonoMat_->Threshold(1e-16);
    GradMonoMat_->Finalize();

    return (*GradMonoMat_);
}

void CBNF::SetEssentialBoundaryConditions(const std::vector<std::unique_ptr<EssentialBC>>& ess_bcs, 
                                            mfem::BlockVector& b, mfem::BlockVector& x)
{
    // Check to make sure essential and traction boundary conditions are not being applied to the same DOF
    if (tr_bcs_ != nullptr)
    {
        bool same_space, same_bdr_attr, same_comp;
        for (int i=0; i<ess_bcs.size(); i++)
        {
            for (int j=0; j<tr_bcs_->size(); j++)
            {
                same_space = (ess_bcs[i]->GetFiniteElementSpace() == (*tr_bcs_)[j]->GetFiniteElementSpace());
                same_bdr_attr = (ess_bcs[i]->GetBoundaryAttribute() == (*tr_bcs_)[j]->GetBoundaryAttribute());
                same_comp = (ess_bcs[i]->GetComponent() == (*tr_bcs_)[j]->GetComponent());
                MFEM_VERIFY(!(same_space && same_bdr_attr && same_comp), "Attempted to apply essential"
                                "and traction boundary conditions to the same degree of freedom.");
            }
        }
    }

    // Make sure that essential boundary condition is valid
    for (int i=0; i<ess_bcs.size(); i++)
    {
        MFEM_VERIFY(ess_bcs[i]->GetFiniteElementSpace() < fes.Size(), 
                    "Unrecognized finite element space in essential boundary condition.");
        MFEM_VERIFY(ess_bcs[i]->GetBoundaryAttribute() <= fes[0]->GetMesh()->bdr_attributes.Max(), 
                    "Unrecognized boundary attribute in essential boundary condition.");
    }

    ess_bcs_ = &ess_bcs;
    UpdateEssentialBoundaryConditions(1., x);
    ess_tdofs_set_ = true; // Now updating will not append vdofs
    
    for (int i=0; i<fes.Size(); i++)
    {
        b.GetBlock(i).SetSubVector(*ess_tdofs[i], 0.);
    }
}

void CBNF::SetTractionBoundaryConditions(const std::vector<std::unique_ptr<TractionBC>>& tr_bcs)
{
    // Verify that at least one boundaray integrator is set
    MFEM_VERIFY(bnfi.Size(), "Micromorphic traction boundary integrator must be added to set traction BCs.");

    // Check to make sure essential and traction boundary conditions are not being applied to the same DOF
    if (ess_bcs_ != nullptr)
    {
        bool same_space, same_bdr_attr, same_comp;

        for (int i=0; i<tr_bcs.size(); i++)
        {
            for (int j=0; j<ess_bcs_->size(); j++)
            {
                same_space = (tr_bcs[i]->GetFiniteElementSpace() == (*ess_bcs_)[j]->GetFiniteElementSpace());
                same_bdr_attr = (tr_bcs[i]->GetBoundaryAttribute() == (*ess_bcs_)[j]->GetBoundaryAttribute());
                same_comp = (tr_bcs[i]->GetComponent() == (*ess_bcs_)[j]->GetComponent());
                MFEM_VERIFY(!(same_space && same_bdr_attr && same_comp), "Attempted to apply essential"
                                "and traction boundary conditions to the same degree of freedom.");
            }
        }
    }

    // Make sure that traction boundary condition is valid
    for (int i=0; i<tr_bcs.size(); i++)
    {
        MFEM_VERIFY(tr_bcs[i]->GetFiniteElementSpace() < fes.Size(), 
                    "Unrecognized finite element space in traction boundary condition.");
        MFEM_VERIFY(tr_bcs[i]->GetBoundaryAttribute() <= fes[0]->GetMesh()->bdr_attributes.Max(), 
                        "Unrecognized boundary attribute in traction boundary condition.");
    }
    
    tr_bcs_ = &tr_bcs;
    UpdateTractionBoundaryConditions(1.);
}

void CBNF::UpdateEssentialBoundaryConditions(const double factor, mfem::BlockVector& x)
{
    MFEM_VERIFY(ess_bcs_ != nullptr, "Must set essential boundary conditions before updating.");

    const int dim = fes[0]->GetMesh()->SpaceDimension();
    const int n_attrs = fes[0]->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs), temp_vdofs, point_vdofs;
    mfem::GridFunction x_gf;
    mfem::GridFunction* temp_gf;
    mfem::VectorFunctionCoefficient* ess_bc_func_coeff;
    mfem::VectorGridFunctionCoefficient* ess_bc_gf_coeff;
    int vdim;

    for (int i=0; i<fes.Size(); i++)
    {
        for (int j=0; j<ess_bcs_->size(); j++)
        {
            if ((*ess_bcs_)[j]->GetFiniteElementSpace() == i)
            {
                switch ((*ess_bcs_)[j]->GetType())
                {
                    case BCType::Constant:
                        
                        // Set constant valued essential BC on a boundary attribute
                        bdr_attrs = 0;
                        bdr_attrs[(*ess_bcs_)[j]->GetBoundaryAttribute()-1] = 1;
                        fes[i]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, (*ess_bcs_)[j]->GetComponent());
                        x.GetBlock(i).SetSubVector(temp_vdofs, factor*(*ess_bcs_)[j]->GetValue());
                        if (!ess_tdofs_set_) {ess_tdofs[i]->Append(temp_vdofs);}
                        break;

                    case BCType::Function:
                        
                        // Set a spatial function essential boundary condition on a boundary attribute
                        bdr_attrs = 0;
                        bdr_attrs[(*ess_bcs_)[j]->GetBoundaryAttribute()-1] = 1;
                        fes[i]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, (*ess_bcs_)[j]->GetComponent());
                        
                        // Wrap the function as a vector function coefficient and project it
                        if (i == 0) {vdim = dim;}
                        else if (i == 1) {vdim = dim*dim;}
                        ess_bc_func_coeff = new mfem::VectorFunctionCoefficient(vdim, (*ess_bcs_)[j]->GetFunction());
                        ess_bc_func_coeff->SetTime(factor); // Use "time" to incrementally apply bc
                        x_gf.MakeRef(fes[i], x.GetBlock(i), 0);
                        x_gf.ProjectBdrCoefficient(*ess_bc_func_coeff, bdr_attrs);
                        delete ess_bc_func_coeff;
                        
                        if (!ess_tdofs_set_) {ess_tdofs[i]->Append(temp_vdofs);}
                        break;

                    case BCType::Point:

                        // Set constant valued essential BC at a point
                        point_vdofs = ApplyPointEssentialBoundaryCondition(fes[i], *(*ess_bcs_)[j], x.GetBlock(i), factor);
                        if (!ess_tdofs_set_) {ess_tdofs[i]->Append(point_vdofs);}
                        break;

                    case BCType::Grid:

                        bdr_attrs = 0;
                        bdr_attrs[(*ess_bcs_)[j]->GetBoundaryAttribute()-1] = 1;
                        fes[i]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, (*ess_bcs_)[j]->GetComponent());
                        
                        temp_gf = new mfem::GridFunction((*ess_bcs_)[j]->GetGridFunction());
                        (*temp_gf) *= factor;
                        ess_bc_gf_coeff = new mfem::VectorGridFunctionCoefficient(temp_gf);

                        x_gf.MakeRef(fes[i], x.GetBlock(i), 0);
                        x_gf.ProjectBdrCoefficient(*ess_bc_gf_coeff, bdr_attrs);
                        delete ess_bc_gf_coeff;
                        delete temp_gf;

                        if (!ess_tdofs_set_) {ess_tdofs[i]->Append(temp_vdofs);}
                        break;

                    default:
                        
                        MFEM_ABORT("Invalid essential boundary condition type.");
                }
            }
        }
    }
}

void CBNF::UpdateTractionBoundaryConditions(const double factor)
{
    if (tr_bcs_) // Guard if there are no traction BCs applied
    {  
        // Delete the constant coefficients previously set
        for (int i=0; i<trac_coeffs_.Size(); i++)
        {
            for (int j=0; j<trac_coeffs_[i]->Size(); j++)
            {
                delete (*trac_coeffs_[i])[j];
            }
        }

        int vdim;
        const int dim = fes[0]->GetMesh()->SpaceDimension();
        const int n_attrs = fes[0]->GetMesh()->bdr_attributes.Max();
        auto* cbnfi = dynamic_cast<CustomBlockNonlinearFormIntegrator*>(bnfi[0]);

        trac_coeffs_.SetSize(fes.Size());

        BCType attr_bc_type;
        mfem::Vector const_trac_vals; // Values of the tractions;
        mfem::PWVectorCoefficient* trac_pw_coeff; // Used to pass the a new coefficient to the integrator
        mfem::VectorFunctionCoefficient* trac_func_coeff;
        mfem::Array<int>* bdr_attrs; // List of boundary attributes for both finite element spaces
    
        for (int i=0; i<fes.Size(); i++)
        {
            trac_coeffs_[i] = new mfem::Array<mfem::VectorCoefficient*>;
            bdr_attrs = new mfem::Array<int>;
            
            if (i == 0) {vdim = dim;}
            else if (i == 1) {vdim = dim*dim;}
            const_trac_vals.SetSize(vdim);

            // Coefficient values/functions need to be determined on a per boundary attribute basis
            for (int j=0; j<n_attrs; j++)
            {
                const_trac_vals = 0.;

                // Get the contributions from each traction boundary condition set
                for (int k=0; k<tr_bcs_->size(); k++)
                {
                    if ((*tr_bcs_)[k]->GetFiniteElementSpace() == i && (*tr_bcs_)[k]->GetBoundaryAttribute() == j+1)
                    {
                        attr_bc_type = (*tr_bcs_)[k]->GetType();

                        switch (attr_bc_type)
                        {
                            case BCType::Constant:

                                // Get the values for the constant boundary condition
                                if ((*tr_bcs_)[k]->GetComponent() == -1) {const_trac_vals = factor*(*tr_bcs_)[k]->GetValue();}
                                else {const_trac_vals[(*tr_bcs_)[k]->GetComponent()] = factor*(*tr_bcs_)[k]->GetValue();}
                                break;

                            case BCType::Function: // Only one function can be applied to a given boundary attribute
                                
                                trac_func_coeff = new mfem::VectorFunctionCoefficient(vdim, (*tr_bcs_)[k]->GetFunction());
                                trac_func_coeff->SetTime(factor);
                                trac_coeffs_[i]->Append(trac_func_coeff);
                                bdr_attrs->Append(j+1);
                                break;
                            
                            default:

                                MFEM_ABORT("Invalid traction boundary condition type.");
                        }            
                    }
                }

                // Apply the contributions of all constant traction bcs for this boundary attribute
                if (attr_bc_type == BCType::Constant)
                {
                    trac_coeffs_[i]->Append(new mfem::VectorConstantCoefficient(const_trac_vals));
                    bdr_attrs->Append(j+1);
                }
            }

            // trac_pw_coeff is deleted by the micromorphic traction integrator
            trac_pw_coeff = new mfem::PWVectorCoefficient(vdim, *bdr_attrs, *trac_coeffs_[i]);
            cbnfi->SetTractionCoefficient(trac_pw_coeff, i, true);
            delete bdr_attrs;
        }
    }
}

CBNF::~CustomBlockNonlinearForm()
{
    // Delete matrices
    if (GradBlockMat_) {delete GradBlockMat_;}
    if (GradMonoMat_) {delete GradMonoMat_;}
    
    // Delete traction coefficients and BCType flags
    if (trac_coeffs_.Size())
    {
        for (int i=0; i<trac_coeffs_.Size(); i++)
        {
            for (int j=0; j<trac_coeffs_[i]->Size(); j++)
            {
                delete (*trac_coeffs_[i])[j];
            }
            delete trac_coeffs_[i];
        }
    }
}
