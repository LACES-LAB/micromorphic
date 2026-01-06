#include "CustomBlockNonlinearForm.hpp"

using CBNF = CustomBlockNonlinearForm;
using FDMI = FiniteDeformationMicromorphicIntegrator;

CBNF::CustomBlockNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces)
{
    fes=0;
    BlockGrad = nullptr;
    GradBlockMat_ = nullptr;
    GradMonoMat_ = nullptr;
    ess_bcs_ = nullptr;
    SetSpaces(fespaces);
}

mfem::Operator& CBNF::GetGradient(const mfem::Vector &x) const
{
    mfem::BlockVector bx(const_cast<mfem::Vector&>(x), block_offsets);

    const int skip_zeros = 0;
    mfem::Array<mfem::Array<int>*> vdofs(fes.Size());
    mfem::Array<mfem::Vector*> el_x(fes.Size());
    mfem::Array<const mfem::Vector*> el_x_const(fes.Size());
    mfem::Array2D<mfem::DenseMatrix*> elmats(fes.Size(), fes.Size());
    mfem::Array<const mfem::FiniteElement*>fe(fes.Size());
    mfem::ElementTransformation* T;
    mfem::Array<mfem::DofTransformation *> doftrans(fes.Size()); doftrans = nullptr;
    
    mfem::Mesh *mesh = fes[0]->GetMesh();
    int dim = mesh->SpaceDimension();
    auto* fdmi = dynamic_cast<FDMI*>(dnfi[0]);

    int data_start = 0, el_data_idx = 0;
    
    for (int i=0; i<fes.Size(); ++i)
    {
        el_x_const[i] = el_x[i] = new mfem::Vector();
        vdofs[i] = new mfem::Array<int>;
        for (int j=0; j<fes.Size(); ++j) {elmats(i,j) = new mfem::DenseMatrix();}
    }

    for (int i=0; i<fes.Size(); ++i)
    {
        for (int j=0; j<fes.Size(); ++j)
        {
            if (Grads(i,j) != NULL) {*Grads(i,j) = 0.;}
            else {Grads(i,j) = new mfem::SparseMatrix(fes[i]->GetVSize(), fes[j]->GetVSize());}
        }
    }

    if (dnfi.Size())
    {
        // Which attributes need to be processed?
        mfem::Array<int> attr_marker(mesh->attributes.Size() ? mesh->attributes.Max() : 0);
        attr_marker=0;
        for (int k=0; k<dnfi.Size(); k++)
        {
            if (dnfi_marker[k] == NULL)
            {
                attr_marker = 1;
                break;
            }
            mfem::Array<int> &marker = *dnfi_marker[k];
            MFEM_ASSERT(marker.Size() == attr_marker.Size(), "invalid marker for domain " 
                        "integrator #" << k << ", counting from zero");
            for (int i=0; i<attr_marker.Size(); i++)
            {
                attr_marker[i] |= marker[i];
            }
        }

        for (int i=0; i<fes[0]->GetNE(); ++i)
        {
            const int attr = mesh->GetAttribute(i);
            if (attr_marker[attr-1] == 0) {continue;}

            T = fes[0]->GetElementTransformation(i);
            for (int s=0; s<fes.Size(); ++s)
            {
                fe[s] = fes[s]->GetFE(i);
                doftrans[s] = fes[s]->GetElementVDofs(i, *vdofs[s]);
                
                bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
                if (doftrans[s]) {doftrans[s]->InvTransformPrimal(*el_x[s]);}
            }
            
            fdmi->AssembleElementGrad(fe, *T, el_x_const, elmats);

            for (int j=0; j<fes.Size(); ++j)
            {
                for (int l=0; l<fes.Size(); ++l)
                {
                    if (elmats(j,l)->Height() == 0) {continue;}
                    if (doftrans[j] || doftrans[l])
                    {
                        TransformDual(doftrans[j], doftrans[l], *elmats(j,l));
                    }
                    Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l], *elmats(j,l), skip_zeros);
                }
            }
        }
    }

    if (bnfi.Size())
    {
        // Which boundary attributes need to be processed?
        mfem::Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ? mesh->bdr_attributes.Max() : 0);
        bdr_attr_marker=0;
        for (int k=0; k<bnfi.Size(); k++)
        {
            if (bnfi_marker[k] == NULL)
            {
                bdr_attr_marker = 1;
                break;
            }
            mfem::Array<int> &bdr_marker = *bnfi_marker[k];
            MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(), "invalid boundary marker "
                        "for boundary integrator #" << k << ", counting from zero");
            for (int i=0; i<bdr_attr_marker.Size(); i++)
            {
                bdr_attr_marker[i] |= bdr_marker[i];
            }
        }

        for (int i=0; i<mesh->GetNBE(); i++)
        {
            const int bdr_attr = mesh->GetBdrAttribute(i);
            if (bdr_attr_marker[bdr_attr-1] == 0) {continue;}

            T = fes[0]->GetBdrElementTransformation(i);
            for (int s=0; s<fes.Size(); ++s)
            {
                fe[s] = fes[s]->GetBE(i);
                doftrans[s] = fes[s]->GetBdrElementVDofs(i, *(vdofs[s]));
                bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
                if (doftrans[s]) {doftrans[s]->InvTransformPrimal(*el_x[s]); }
            }

            for (int k=0; k<bnfi.Size(); k++)
            {
                if (bnfi_marker[k] && (*bnfi_marker[k])[bdr_attr-1] == 0) {continue;}

                bnfi[k]->AssembleElementGrad(fe, *T, el_x_const, elmats);

                for (int j=0; j<fes.Size(); ++j)
                {
                    for (int l=0; l<fes.Size(); ++l)
                    {
                        if (elmats(j,l)->Height() == 0) {continue;}
                        if (doftrans[j] || doftrans[l])
                        {
                            TransformDual(doftrans[j], doftrans[l], *elmats(j,l));
                        }
                        Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l], *elmats(j,l), skip_zeros);
                    }
                }
            }
        }
    }

    for (int s=0; s<fes.Size(); ++s)
    {
        for (int i=0; i<ess_tdofs[s]->Size(); ++i)
        {
            for (int j=0; j<fes.Size(); ++j)
            {
                if (s == j)
                {
                    Grads(s,s)->EliminateRowCol((*ess_tdofs[s])[i], mfem::Matrix::DIAG_ONE);
                }
                else
                {
                    Grads(s,j)->EliminateRow((*ess_tdofs[s])[i]);
                    Grads(j,s)->EliminateCol((*ess_tdofs[s])[i]);
                }
            }
        }
    }

    for (int i=0; i<fes.Size(); ++i)
    {
        for (int j=0; j<fes.Size(); ++j)
        {
            if (!Grads(i,j)->Finalized()) {Grads(i,j)->Finalize(skip_zeros);}
            delete elmats(i,j);
        }
        delete vdofs[i];
        delete el_x[i];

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

void CBNF::Mult(const mfem::Vector &x, mfem::Vector &y) const
{
    mfem::BlockVector bx(const_cast<mfem::Vector&>(x), block_offsets);
    mfem::BlockVector by(y, block_offsets);

    by.UseDevice(true);
    by = 0.;
    by.SyncToBlocks();

    mfem::Array<mfem::Vector*> el_x(fes.Size());
    mfem::Array<const mfem::Vector*> el_x_const(fes.Size());
    mfem::Array<mfem::Vector *> el_y(fes.Size());
    mfem::Array<mfem::Array<int>*> vdofs(fes.Size());
    mfem::Array<const mfem::FiniteElement *> fe(fes.Size());
    mfem::ElementTransformation *T;
    mfem::Array<mfem::DofTransformation *> doftrans(fes.Size()); doftrans = nullptr;

    mfem::Mesh *mesh = fes[0]->GetMesh();
    int dim = mesh->SpaceDimension();
    auto* fdmi = dynamic_cast<FDMI*>(dnfi[0]);

    int data_start = 0, el_data_idx = 0;

    for (int s=0; s<fes.Size(); ++s)
    {
        el_x_const[s] = el_x[s] = new mfem::Vector();
        el_y[s] = new mfem::Vector();
        vdofs[s] = new mfem::Array<int>;
    }

    if (dnfi.Size())
    {
        // Which attributes need to be processed?
        mfem::Array<int> attr_marker(mesh->attributes.Size() ? mesh->attributes.Max() : 0);
        attr_marker = 0;
        for (int k=0; k<dnfi.Size(); k++)
        {
            if (dnfi_marker[k] == NULL)
            {
                attr_marker = 1;
                break;
            }
            mfem::Array<int> &marker = *dnfi_marker[k];
            MFEM_ASSERT(marker.Size() == attr_marker.Size(), "invalid marker for "
                            "domain integrator #" << k << ", counting from zero");
            for (int i=0; i<attr_marker.Size(); i++)
            {
                attr_marker[i] |= marker[i];
            }
        }

        for (int i=0; i<fes[0]->GetNE(); ++i)
        {
            const int attr = mesh->GetAttribute(i);
            if (attr_marker[attr-1] == 0) { continue; }

            T = fes[0]->GetElementTransformation(i);
            
            for (int s=0; s<fes.Size(); ++s)
            {
                doftrans[s] = fes[s]->GetElementVDofs(i, *(vdofs[s]));
                fe[s] = fes[s]->GetFE(i);
                
                bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
                if (doftrans[s]) {doftrans[s]->InvTransformPrimal(*el_x[s]);}
            }
            
            fdmi->AssembleElementVector(fe, *T, el_x_const, el_y);

            for (int s=0; s<fes.Size(); ++s)
            {
                if (el_y[s]->Size() == 0) { continue; }
                if (doftrans[s]) {doftrans[s]->TransformDual(*el_y[s]);}
                by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
            }
        }
    }

    if (bnfi.Size())
    {
        // Which boundary attributes need to be processed?
        mfem::Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                    mesh->bdr_attributes.Max() : 0);
        bdr_attr_marker = 0;
        for (int k=0; k<bnfi.Size(); k++)
        {
            if (bnfi_marker[k] == NULL)
            {
                bdr_attr_marker = 1;
                break;
            }
            mfem::Array<int> &bdr_marker = *bnfi_marker[k];
            MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),"invalid boundary " 
                        "marker for boundary integrator #" << k << ", counting from zero");
            for (int i=0; i<bdr_attr_marker.Size(); i++)
            {
                bdr_attr_marker[i] |= bdr_marker[i];
            }
        }

        for (int i=0; i<mesh->GetNBE(); i++)
        {
            const int bdr_attr = mesh->GetBdrAttribute(i);
            if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

            T = fes[0]->GetBdrElementTransformation(i);
            for (int s=0; s<fes.Size(); ++s)
            {
                doftrans[s] = fes[s]->GetBdrElementVDofs(i, *(vdofs[s]));
                fe[s] = fes[s]->GetBE(i);
                bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
                if (doftrans[s]) {doftrans[s]->InvTransformPrimal(*el_x[s]); }
            }

            for (int k=0; k<bnfi.Size(); k++)
            {
                if (bnfi_marker[k] && (*bnfi_marker[k])[bdr_attr-1] == 0) {continue;}

                bnfi[k]->AssembleElementVector(fe, *T, el_x_const, el_y);

                for (int s=0; s<fes.Size(); ++s)
                {
                    if (el_y[s]->Size() == 0) { continue; }
                    if (doftrans[s]) {doftrans[s]->TransformDual(*el_y[s]); }
                    by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
                }
            }
        }
    }

    by.SyncFromBlocks();

    for (int s=0; s<fes.Size(); s++)
    {
        by.GetBlock(s).SetSubVector(*ess_tdofs[s], 0.);

        delete vdofs[s];
        delete el_y[s];
        delete el_x[s];
    }
}

void CBNF::SetEssentialBoundaryConditions(const std::vector<EssentialBoundaryCondition>& ess_bcs, 
                                            mfem::BlockVector& b, mfem::BlockVector& x)
{
    ess_bcs_ = &ess_bcs;
    
    const int n_attrs = fes[0]->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs);
    mfem::Array<int> temp_vdofs;
    
    for (int i=0; i<fes.Size(); i++)
    {
        for (int j=0; j<ess_bcs.size(); j++)
        {
            MFEM_VERIFY(ess_bcs[j].GetFiniteElementSpace()<fes.Size(), 
                        "Unrecognized finite element space in essential boundary condition.");

            if (ess_bcs[j].GetFiniteElementSpace() == i)
            {
                MFEM_VERIFY(ess_bcs[j].GetBoundaryAttribute()<n_attrs, 
                            "Unrecognized boundary attribute in essential boundary condition.");
                bdr_attrs = 0;
                bdr_attrs[ess_bcs[j].GetBoundaryAttribute()] = 1;
                fes[i]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, ess_bcs[j].GetComponent());
                ess_tdofs[i]->Append(temp_vdofs);
                
                // Set the value(s) of the essential boundary condition
                if (ess_bcs[j].IsConstantOnBoundaryAttribute()) 
                {x.GetBlock(i).SetSubVector(temp_vdofs, ess_bcs[j].GetValue());}
                else 
                {EvalEssentialBoundaryConditionFunc(ess_bcs[j], temp_vdofs, x);}
            }
        }

        b.GetBlock(i).SetSubVector(*ess_tdofs[i], 0.);
    }
}

void CBNF::EvalEssentialBoundaryConditionFunc(const EssentialBoundaryCondition& bc, const mfem::Array<int>& bc_vdofs, 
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

const std::vector<EssentialBoundaryCondition>& CBNF::GetEssentialBoundaryConditions() const
{
    MFEM_VERIFY(ess_bcs_, "Essential boundary condition array must be set.");
    return *ess_bcs_;
}
