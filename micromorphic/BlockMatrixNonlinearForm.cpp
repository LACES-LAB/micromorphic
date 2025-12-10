#include "BlockMatrixNonlinearForm.hpp"

using BMNF = BlockMatrixNonlinearForm;

BMNF::BlockMatrixNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces)
{
    fes = 0;
    BlockGrad = nullptr;
    GradBlockMat_ = nullptr;
    GradMonoMat_ = nullptr;
    ess_bcs_ = nullptr;
    SetSpaces(fespaces);
}

void BMNF::SetEssentialBoundaryConditions(const mfem::Array<EssentialBC>& ess_bcs, mfem::BlockVector& b, mfem::BlockVector& x)
{
    ess_bcs_ = &ess_bcs;
    
    int n_attrs = fes[0]->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs);
    mfem::Array<int> temp_tdofs;
    
    for (int i=0; i<fes.Size(); i++)
    {
        for (int j=0; j<ess_bcs.Size(); j++)
        {
            MFEM_VERIFY(ess_bcs[j].space_ < fes.Size(), "Finite element space specified not valid.");

            if (ess_bcs[j].space_ == i)
            {
                MFEM_VERIFY((ess_bcs[j].bdr_attr_ >= 0) && (ess_bcs[j].bdr_attr_ < n_attrs), "Boundary attributes must be >= zero.");
                bdr_attrs = 0;
                bdr_attrs[ess_bcs[j].bdr_attr_] = 1;
                fes[i]->GetEssentialTrueDofs(bdr_attrs, temp_tdofs, ess_bcs[j].component_);
                ess_tdofs[i]->Append(temp_tdofs);
                x.GetBlock(i).SetSubVector(temp_tdofs, ess_bcs[j].value_);
            }
        }

        b.GetBlock(i).SetSubVector(*ess_tdofs[i], 0.);
    }
}

const mfem::Array<EssentialBC>& BMNF::GetEssentialBoundaryConditions() const
{
    MFEM_VERIFY(ess_bcs_, "Essential boundary condition array must be set.");
    return *ess_bcs_;
}

mfem::Operator& BMNF::GetGradient(const mfem::Vector &x) const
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
                    mGrads(s, s)->EliminateRowCol((*ess_tdofs[s])[i], mfem::Matrix::DIAG_ONE);
                }
                else
                {
                    mGrads(s, j)->EliminateRow((*ess_tdofs[s])[i]);
                    mGrads(j, s)->EliminateCol((*ess_tdofs[s])[i]);
                }
            }
        }
    }

    // Below is modified from the MFEM code to create a single mfem::SparseMatrix
    delete GradBlockMat_;
    GradBlockMat_ = new mfem::BlockMatrix(block_trueOffsets);
    for (int i=0; i<fes.Size(); ++i)
    {
        for (int j=0; j<fes.Size(); ++j)
        {
            GradBlockMat_->SetBlock(i, j, mGrads(i, j));
        }
    }
    delete GradMonoMat_;
    GradMonoMat_ = GradBlockMat_->CreateMonolithic();
    GradMonoMat_->Threshold(1e-16);
    GradMonoMat_->Finalize();

    return (*GradMonoMat_);
}
