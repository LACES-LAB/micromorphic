#include "GlobalStaticCondensation.hpp"

void GlobalStaticCondensation::AddGlobalLinearSystem(mfem::SparseMatrix* const A, mfem::Vector* const x, 
                                                        mfem::Vector* const b, const bool own_A)
{
    MFEM_VERIFY(A->Width() == x->Size(), "Matrix width and solution vector size must be the same.")
    MFEM_VERIFY(x->Size() == b->Size(), "Solution and right hand side vector must be of same size.")
    
    A_ = A;
    x_ = x;
    b_ = b;

    own_A_ = own_A;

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
    MFEM_VERIFY((A_ != nullptr && x_ != nullptr && b_ != nullptr), "The global system must be added before "
                "attempting to condense it.");

    // Determine the BC count (shift of a given index)
    bc_count_[0] = bc_marker_list_[0];
    for(int ii=1; ii<bc_marker_list_.Size(); ii++)
    {
        bc_count_[ii] = bc_count_[ii-1] + bc_marker_list_[ii];
    }

    int cond_size = bc_marker_list_.Size() - bc_marker_list_.Sum();

    const int *I = A_->GetI();
    const int *J = A_->GetJ();
    const mfem::real_t *data = A_->GetData();

    // Determine the number of non-zero entries after eliminating BCs
    int nnz = 0;
    for (int ii=0; ii<A_->Height(); ii++)
    {
        if (bc_marker_list_[ii] == 0)
        {
            for (int jj=I[ii]; jj<I[ii+1]; jj++) 
            {
                if (bc_marker_list_[J[jj]] == 0)
                {
                    nnz++;
                }
            }
        }
    }

    x_cond_ = mfem::Vector(cond_size);
    x_cond_ = 0.;
    b_cond_ = mfem::Vector(cond_size);
    b_cond_ = 0.;

    int* I_cond = new int[cond_size+1];
    int* J_cond = new int[nnz];
    mfem::real_t* data_cond = new mfem::real_t[nnz];

    int cond_row = 0;
    int I_val = 0;
    I_cond[0] = 0;

    for (int ii=0; ii<A_->Height(); ii++)
    {
        if (bc_marker_list_[ii] == 0)
        {
            for (int jj=I[ii]; jj<I[ii+1]; jj++) 
            {
                if (bc_marker_list_[J[jj]] == 0)
                {
                    J_cond[I_val] = J[jj] - bc_count_[J[jj]]; // Populate condensed J
                    data_cond[I_val] = data[jj]; // Populate condensed data
                    I_val++;
                }
                else if (bc_marker_list_[J[jj]] == 1)
                {
                    b_cond_[cond_row] -= data[jj] * (*x_)[J[jj]]; // Subtract essential BCs
                }
            }
            b_cond_[cond_row] += (*b_)[ii]; // Add existing rhs terms
            I_cond[cond_row+1] = I_val; // Populate condensed I array
            cond_row++;
        }
    }

    A_cond_ = mfem::SparseMatrix(I_cond, J_cond, data_cond, cond_size, cond_size, true, true, false);
    A_cond_.Finalize();
    A_cond_.SortColumnIndices();
}

void GlobalStaticCondensation::GetCondensedDiagonal(mfem::Vector& diag)
{
    A_cond_.GetDiag(diag);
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
    r_ = r;
    r_cond_.SetSize(B_->Height()); // Rows do not get condensed so we know the height
    r_cond_ = 0.;
}

void GlobalStaticCondensation::CondenseConstraintSystem()
{
    MFEM_VERIFY(bc_count_[bc_count_.Size()-1] > 0, "The global system must be condensed before "
                "condensing the constraint system");

    int n_rows = B_->Height();
    int n_cols = bc_marker_list_.Size() - bc_marker_list_.Sum();

    const int *I = B_->GetI();
    const int *J = B_->GetJ();
    const mfem::real_t *data = B_->GetData();

    // Determine the number of non-zero entries after eliminating BCs
    int nnz = 0;
    for (int ii=0; ii<n_rows; ii++)
    {
        if (bc_marker_list_[ii] == 0)
        {
            for (int jj=I[ii]; jj<I[ii+1]; jj++) 
            {
                if (bc_marker_list_[J[jj]] == 0)
                {
                    nnz++;
                }
            }
        }
    }

    int* I_cond = new int[n_rows+1];
    int* J_cond = new int[nnz];
    mfem::real_t* data_cond = new mfem::real_t[nnz];

    int cond_row = 0;
    int I_val = 0;
    I_cond[0] = 0;

    for (int ii=0; ii<n_rows; ii++)
    {
        if (bc_marker_list_[ii] == 0)
        {
            for (int jj=I[ii]; jj<I[ii+1]; jj++) 
            {
                if (bc_marker_list_[J[jj]] == 0)
                {
                    J_cond[I_val] = J[jj] - bc_count_[J[jj]]; // Populate condensed J
                    data_cond[I_val] = data[jj]; // Populate condensed data
                    I_val++;
                }
                else if (bc_marker_list_[J[jj]] == 1)
                {
                    r_cond_[cond_row] -= data[jj] * (*x_)[J[jj]]; // Subtract essential BCs
                }
            }
            r_cond_[cond_row] += (*r_)[ii]; // Add existing rhs terms
            I_cond[cond_row+1] = I_val; // Populate condensed I array
            cond_row++;
        }
    }

    B_cond_ = mfem::SparseMatrix(I_cond, J_cond, data_cond, n_rows, n_cols, true, true, false);
    B_cond_.Finalize();
    B_cond_.SortColumnIndices();
}

GlobalStaticCondensation::~GlobalStaticCondensation()
{
    if (own_A_) {delete A_;}
}
