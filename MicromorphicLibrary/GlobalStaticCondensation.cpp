#include "GlobalStaticCondensation.hpp"

void GlobalStaticCondensation::AddGlobalLinearSystem(mfem::SparseMatrix* const A, mfem::Vector* const x, 
                                                        mfem::Vector* const b)
{
    MFEM_VERIFY(A->Width() == x->Size(), "Matrix width and solution vector size must be the same.")
    MFEM_VERIFY(x->Size() == b->Size(), "Solution and right hand side vector must be of same size.")
    
    A_ = A;
    x_ = x;
    b_ = b;

    bc_marker_list_.SetSize(x->Size());
    bc_marker_list_ = 0;
    bc_count_.SetSize(x->Size());
    bc_count_ = 0;
}

void GlobalStaticCondensation::AddBlockOffsets(const mfem::Array<int>& BlockOffsets)
{
    BlockOffsets_ = BlockOffsets;
}

void GlobalStaticCondensation::AddBoundaryConditionVDofs(const mfem::Array<int>& VDofs, const int block)
{
    if (BlockOffsets_.Size() == 0 && block != 0)
    {
        MFEM_ABORT("AddBlockOffsets() must be called before attempting to add VDofs to a non-zero block.");
    }

    for (int ii=0; ii<VDofs.Size(); ii++)
    {
        bc_marker_list_[VDofs[ii]+BlockOffsets_[block]] = 1;
    }
}

void GlobalStaticCondensation::CondenseGlobalLinearSystem()
{
    MFEM_VERIFY(bc_marker_list_.Size() != 0, "Essential boundary conditions must be added before condensing "
                "the global system.");
    MFEM_VERIFY((A_ != nullptr && x_ != nullptr && b_ !=nullptr), "The global system must be added before "
                "attempting to condense it.");
    
    bc_count_[0] = bc_marker_list_[0];
    for(int ii=1; ii<bc_marker_list_.Size(); ii++)
    {
        bc_count_[ii] = bc_count_[ii-1] + bc_marker_list_[ii];
    }

    int CondensedSystemSize = bc_marker_list_.Size() - bc_marker_list_.Sum();
    A_cond_ = mfem::SparseMatrix(CondensedSystemSize);
    A_cond_ = 0.;
    x_cond_ = mfem::Vector(CondensedSystemSize);
    x_cond_ = 0.;
    b_cond_ = mfem::Vector(CondensedSystemSize);
    b_cond_ = 0.;

    int cond_row = 0;
    int cond_col = 0;

    const int *I = A_->GetI();
    const int *J = A_->GetJ();
    const mfem::real_t *data = A_->GetData();

    for (int ii=0; ii<A_->Height(); ii++)
    {
        if (bc_marker_list_[ii] == 0)
        {
            for (int jj=I[ii]; jj<I[ii+1]; jj++)
            {
                if (bc_marker_list_[J[jj]] == 0)
                {
                    cond_col = J[jj] - bc_count_[J[jj]];
                    A_cond_.Set(cond_row, cond_col, data[jj]); // assemble stiffness matrix
                }
                else if (bc_marker_list_[J[jj]] == 1)
                {
                    b_cond_[cond_row] -= data[jj] * (*x_)[J[jj]]; // subtract essential BCs
                }
            }
            b_cond_[cond_row] += (*b_)[ii]; // add existing rhs terms
            cond_row++;
        }
    }
    A_cond_.Finalize();
    A_cond_.SortColumnIndices();
}

void GlobalStaticCondensation::RegularizeCondensedMatrix(double perturbation)
{
    MFEM_VERIFY((A_cond_.Height() != 0 && x_cond_.Size() != 0 && b_cond_.Size() != 0), "The global linear system "
                "must be condensed before attempting to regularize it.");

    const int *I = A_cond_.GetI();
    const int *J = A_cond_.GetJ();
    mfem::real_t *data = A_cond_.GetData();

    for (int ii=0; ii<A_cond_.Height(); ii++)
    {
        for (int jj=I[ii]; jj<I[ii+1]; jj++)
        {
            if (ii == J[jj]) 
            {
                data[jj] += perturbation;
                break;
            }
        }
    }
}

void GlobalStaticCondensation::RecoverGlobalSolution()
{
    int jj = 0;
    for (int ii=0; ii<x_->Size(); ii++)
    {
        if (bc_marker_list_[ii] == 0)
        {
            (*x_)[ii] = x_cond_[jj];
            jj++;
        }
    }
}

void GlobalStaticCondensation::AddConstraintSystem(mfem::SparseMatrix* const B, mfem::Vector* const r)
{
    B_ = B;
    B_cond_ = mfem::SparseMatrix(B_->Height(), bc_marker_list_.Size() - bc_marker_list_.Sum());
    B_cond_ = 0.;
    
    r_ = r;
    r_cond_.SetSize(B_->Height());
    r_cond_ = 0.;
}

void GlobalStaticCondensation::CondenseConstraintSystem()
{
    int cond_row = 0;
    int cond_col = 0;

    const int *I = B_->GetI();
    const int *J = B_->GetJ();
    const mfem::real_t *data = B_->GetData();

    for (int ii=0; ii<B_->Height(); ii++)
    {
        for (int jj=I[ii]; jj<I[ii+1]; jj++)
        {
            if (bc_marker_list_[J[jj]] == 0)
            {
                cond_col = J[jj] - bc_count_[J[jj]];
                B_cond_.Set(cond_row, cond_col, data[jj]); // assemble stiffness matrix
            }
            else if (bc_marker_list_[J[jj]] == 1)
            {
                r_cond_[cond_row] -= data[jj] * (*x_)[J[jj]]; // subtract essential BCs
            }
        }
        cond_row++;
    }
    B_cond_.Finalize();
}
