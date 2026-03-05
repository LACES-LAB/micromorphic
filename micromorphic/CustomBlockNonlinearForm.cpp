#include "CustomBlockNonlinearForm.hpp"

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

void CBNF::ApplyFuncEssentialBoundaryCondition(const EssentialBoundaryCondition& bc, const mfem::Array<int>& bc_vdofs, 
                                                mfem::BlockVector& x, const double factor) const 
{
    const mfem::FiniteElementSpace* fespace = fes[bc.GetFiniteElementSpace()];
    const int dim = fespace->GetMesh()->SpaceDimension();

    mfem::Array<int> vdofs;
    mfem::DenseMatrix coords;
    int gbl_idx = 0;

    for(int bdr_el=0; bdr_el<fespace->GetNBE(); bdr_el++)
    {
        const mfem::FiniteElement *BE = fespace->GetBE(bdr_el);
        int dof = BE->GetDof();
        
        coords.SetSize(dim, dof);
        coords=0.;
        
        mfem::ElementTransformation *Tr = fespace->GetBdrElementTransformation(bdr_el);
        const mfem::IntegrationRule nodes = BE->GetNodes(); 
        Tr->Transform(nodes, coords);

        vdofs.SetSize(dim*dof);
        fespace->GetBdrElementVDofs(bdr_el, vdofs);

        if (dim == 2)
        {
            for (int i=0; i<dof; i++)
            {
                gbl_idx = vdofs[i+bc.GetComponent()*dof];
                if (bc_vdofs.Find(gbl_idx) >= 0)
                {
                    x.GetBlock(bc.GetFiniteElementSpace())[gbl_idx] = factor*bc.GetValue(coords(0,i), coords(1,i), 0.);
                }
            }
        }
        else if (dim == 3)
        {
            for(int i=0; i<dof; i++)
            {   
                gbl_idx = vdofs[i+bc.GetComponent()*dof];
                if (bc_vdofs.Find(gbl_idx) >= 0)
                {
                    x.GetBlock(bc.GetFiniteElementSpace())[gbl_idx] = factor*bc.GetValue(coords(0,i), coords(1,i), coords(2,i));
                }
            }
        }
        else {MFEM_ABORT("Unrecognized mesh dimension when setting essential boundary condition function values.");}
    }
}

const int CBNF::ApplyPointEssentialBoundaryCondition(const EssentialBoundaryCondition& bc, mfem::BlockVector& x, 
                                                        const double factor) const 
{
    const int fes_idx = bc.GetFiniteElementSpace();
    const mfem::FiniteElementSpace* fespace = fes[fes_idx];
    const int dim = fespace->GetMesh()->SpaceDimension();

    mfem::Array<int> vdofs;
    mfem::DenseMatrix coords;
    int point_vdof;
    bool set = false;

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
                vdofs.SetSize(dim*dof);
                fespace->GetElementVDofs(el, vdofs);
                point_vdof = vdofs[i+dof*bc.GetComponent()];
                x.GetBlock(fes_idx)[point_vdof] = factor*bc.GetValue();
                set = true;
                break;
            }
        }
        if (set) {break;}
    }
    return point_vdof;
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

void CBNF::SetEssentialBoundaryConditions(const std::vector<EssentialBoundaryCondition>& ess_bcs, 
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
                same_space = (ess_bcs[i].GetFiniteElementSpace() == (*tr_bcs_)[j].GetFiniteElementSpace());
                same_bdr_attr = (ess_bcs[i].GetBoundaryAttribute() == (*tr_bcs_)[j].GetBoundaryAttribute());
                same_comp = (ess_bcs[i].GetComponent() == (*tr_bcs_)[j].GetComponent());
                MFEM_VERIFY (!(same_space && same_bdr_attr && same_comp), "Attempted to apply essential"
                                "and traction boundary conditions to the same degree of freedom.");
            }
        }
    }

    // Make sure that essential boundary condition is valid
    for (int i=0; i<ess_bcs.size(); i++)
    {
        MFEM_VERIFY(ess_bcs[i].GetFiniteElementSpace() < fes.Size(), 
                    "Unrecognized finite element space in essential boundary condition.");
        MFEM_VERIFY(ess_bcs[i].GetBoundaryAttribute() < fes[0]->GetMesh()->bdr_attributes.Max(), 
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

void CBNF::SetTractionBoundaryConditions(const std::vector<TractionBoundaryCondition>& tr_bcs)
{
    // Check to make sure essential and traction boundary conditions are not being applied to the same DOF
    if (ess_bcs_ != nullptr)
    {
        bool same_space, same_bdr_attr, same_comp;

        for (int i=0; i<tr_bcs.size(); i++)
        {
            for (int j=0; j<ess_bcs_->size(); j++)
            {
                same_space = (tr_bcs[i].GetFiniteElementSpace() == (*ess_bcs_)[j].GetFiniteElementSpace());
                same_bdr_attr = (tr_bcs[i].GetBoundaryAttribute() == (*ess_bcs_)[j].GetBoundaryAttribute());
                same_comp = (tr_bcs[i].GetComponent() == (*ess_bcs_)[j].GetComponent());
                MFEM_VERIFY (!(same_space && same_bdr_attr && same_comp), "Attempted to apply essential"
                                "and traction boundary conditions to the same degree of freedom.");
            }
        }
    }

    // Make sure that traction boundary condition is valid
    for (int i=0; i<tr_bcs.size(); i++)
    {
        MFEM_VERIFY(tr_bcs[i].GetFiniteElementSpace() < fes.Size(), 
                    "Unrecognized finite element space in traction boundary condition.");
        MFEM_VERIFY(tr_bcs[i].GetBoundaryAttribute() < fes[0]->GetMesh()->bdr_attributes.Max(), 
                        "Unrecognized boundary attribute in traction boundary condition.");
    }
    
    tr_bcs_ = &tr_bcs;
    UpdateTractionBoundaryConditions(1.);
}

void CBNF::UpdateEssentialBoundaryConditions(const double factor, mfem::BlockVector& x) const
{
    MFEM_VERIFY(ess_bcs_ != nullptr, "Must set essential boundary conditions before updating.");

    const int n_attrs = fes[0]->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs);
    mfem::Array<int> temp_vdofs;

    for (int i=0; i<fes.Size(); i++)
    {
        for (int j=0; j<ess_bcs_->size(); j++)
        {
            if ((*ess_bcs_)[j].GetFiniteElementSpace() == i)
            {   
                // Set constant valued essential BC on a boundary attribute
                if ((*ess_bcs_)[j].IsConstantOnBoundaryAttribute() && !(*ess_bcs_)[j].AppliesToPoint()) 
                {    
                    bdr_attrs = 0;
                    bdr_attrs[(*ess_bcs_)[j].GetBoundaryAttribute()] = 1;
                    fes[i]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, (*ess_bcs_)[j].GetComponent());
                    x.GetBlock(i).SetSubVector(temp_vdofs, factor*(*ess_bcs_)[j].GetValue());
                    if (!ess_tdofs_set_) {ess_tdofs[i]->Append(temp_vdofs);}
                }
                // Set constant valued essential BC at a point
                else if ((*ess_bcs_)[j].IsConstantOnBoundaryAttribute() && (*ess_bcs_)[j].AppliesToPoint())
                {
                    const int point_vdof = ApplyPointEssentialBoundaryCondition((*ess_bcs_)[j], x, factor);
                    if (!ess_tdofs_set_) {ess_tdofs[i]->Append(point_vdof);}
                }
                // Set a spatial function essential boundary condition on a boudnary attribute
                else if (!(*ess_bcs_)[j].IsConstantOnBoundaryAttribute() && !(*ess_bcs_)[j].AppliesToPoint())
                {
                    bdr_attrs = 0;
                    bdr_attrs[(*ess_bcs_)[j].GetBoundaryAttribute()] = 1;
                    fes[i]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, (*ess_bcs_)[j].GetComponent());
                    ApplyFuncEssentialBoundaryCondition((*ess_bcs_)[j], temp_vdofs, x, factor);
                    if (!ess_tdofs_set_) {ess_tdofs[i]->Append(temp_vdofs);}
                }
            }
        }
    }
}

void CBNF::UpdateTractionBoundaryConditions(const double factor) const
{
    if (tr_bcs_)
    {
        MFEM_VERIFY(bnfi.Size(), "Boundary integrator must be added to set traction BCs.");

        const int n_attrs = fes[0]->GetMesh()->bdr_attributes.Max();
        auto* fdmti = dynamic_cast<FDMicromorphicTractionIntegrator*>(bnfi[0]);
        mfem::Vector trac_comp(n_attrs);
        mfem::VectorArrayCoefficient* tractions;

        for (int i=0; i<fes.Size(); i++)
        {
            // Check which type of tractions are applied
            bool in_fespace = false;
            for (int j=0; j<tr_bcs_->size(); j++)
            {
                if ((*tr_bcs_)[j].GetFiniteElementSpace() == i)
                {
                    in_fespace = true; 
                    break;
                }
            }

            if (in_fespace)
            {
                int vdim = fes[i]->GetVDim();
                tractions = new mfem::VectorArrayCoefficient(vdim);
                for (int c=0; c<vdim; c++)
                {
                    trac_comp = 0.;
                    for (int j=0; j<(*tr_bcs_).size(); j++)
                    {
                        MFEM_VERIFY((*tr_bcs_)[j].GetFiniteElementSpace() < fes.Size(), 
                                    "Unrecognized finite element space in traction boundary condition.");

                        if (((*tr_bcs_)[j].GetFiniteElementSpace() == i) && ((*tr_bcs_)[j].GetComponent() == c))
                        {
                            trac_comp[(*tr_bcs_)[j].GetBoundaryAttribute()] = factor*(*tr_bcs_)[j].GetValue();
                        }
                    }
                    tractions->Set(c, new mfem::PWConstCoefficient(trac_comp));
                }
                fdmti->SetTractionCoefficient(tractions, i, true);
            }
        }
    }
}

CBNF::~CustomBlockNonlinearForm()
{
    if (GradBlockMat_) {delete GradBlockMat_;}
    if (GradMonoMat_) {delete GradMonoMat_;}
}
