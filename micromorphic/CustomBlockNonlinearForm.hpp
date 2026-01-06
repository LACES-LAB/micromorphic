#ifndef CUSTOMBLOCKNONLINEARFORM_HPP
#define CUSTOMBLOCKNONLINEARFORM_HPP

#include "mfem.hpp"
#include "EssentialBoundaryCondition.hpp"
#include "MicromorphicIntegrator.hpp"
#include <vector>
#include <algorithm>

class CustomBlockNonlinearForm : public mfem::BlockNonlinearForm
{
    private:

        // Used to create a monolithic mfem::SparseMatrix operator 
        // to use with the mfem::UMFPackSolver
        mutable mfem::BlockMatrix* GradBlockMat_;
        mutable mfem::SparseMatrix* GradMonoMat_;
        
        // Vector of boundary conditions to be incrementally applied
        const std::vector<EssentialBoundaryCondition>* ess_bcs_;

    public:
        
        CustomBlockNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces);

        // Creates and returns a SparseMatrix operator to enable use of UMFPack direct solvers
        [[nodiscard]] mfem::Operator& GetGradient(const mfem::Vector& x) const override;

        // Modified from BlockNonlinearForm::Mult to enable use of hybrid Lagrangian scheme
        // Does not support prologation or the use of face-type integrators
        void Mult(const mfem::Vector &x, mfem::Vector &y) const override;

        // Set the essential boundary conditions 
        void SetEssentialBoundaryConditions(const std::vector<EssentialBoundaryCondition>& ess_bcs, 
                                                mfem::BlockVector& b, mfem::BlockVector& x);
        
        // Evaluate the and apply spatially dependent essential boundary condition function multiplied by
        // factor at bc_vdofs within the solution vector x
        void EvalEssentialBoundaryConditionFunc(const EssentialBoundaryCondition& bc, const mfem::Array<int>& bc_vdofs, 
                                                mfem::BlockVector& x, const double factor = 1.) const;

        // Get the applied essential boundary conditions
        [[nodiscard]] const std::vector<EssentialBoundaryCondition>& GetEssentialBoundaryConditions() const;

        // Get the finite element spaces 
        [[nodiscard]] const mfem::Array<mfem::FiniteElementSpace*>& GetFiniteElementSpaces() const {return fes;}
};

#endif 
