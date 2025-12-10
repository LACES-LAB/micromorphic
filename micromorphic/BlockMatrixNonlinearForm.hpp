#ifndef BLOCKMATRIXNONLINEARFORM_HPP
#define BLOCKMATRIXNONLINEARFORM_HPP

#include "mfem.hpp"

struct EssentialBC
{
    int bdr_attr_;
    int space_;
    int component_;
    double value_;

    EssentialBC() = default;

    EssentialBC(int bdr_attr, int space, int component, double value)
     : bdr_attr_(bdr_attr), space_(space), component_(component), value_(value) {}
};

class BlockMatrixNonlinearForm : public mfem::BlockNonlinearForm
{
    private:

        mutable mfem::BlockMatrix* GradBlockMat_;
        mutable mfem::SparseMatrix* GradMonoMat_;
        const mfem::Array<EssentialBC>* ess_bcs_;

    public:
        
        BlockMatrixNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces);

        // Set the essential boundary conditions 
        void SetEssentialBoundaryConditions(const mfem::Array<EssentialBC>& ess_bcs, mfem::BlockVector& b, mfem::BlockVector& x);

        // Get the applied essential boundary conditions
        const mfem::Array<EssentialBC>& GetEssentialBoundaryConditions() const;

        // Get the finite element spaces 
        const mfem::Array<mfem::FiniteElementSpace*>& GetFiniteElementSpaces() const {return fes;}

        // Creates and returns a SparseMatrix operator to enable use of UMFPack direct solvers
        mfem::Operator& GetGradient(const mfem::Vector& x) const override;
};

#endif 
