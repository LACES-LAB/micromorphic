#ifndef CUSTOMBLOCKNONLINEARFORM_HPP
#define CUSTOMBLOCKNONLINEARFORM_HPP

#include "mfem.hpp"
#include "BoundaryCondition.hpp"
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
        
        // Vectors of essential and traction boundary conditions to be incrementally applied
        const std::vector<EssentialBoundaryCondition>* ess_bcs_;
        const std::vector<TractionBoundaryCondition>* tr_bcs_;

        // Flag to determine whether to append to ess_tdofs
        bool ess_tdofs_set_ = false;

        // Evaluate the and apply spatially dependent essential boundary condition function
        // multiplied by factor at bc_vdofs within the solution vector x
        void ApplyFuncEssentialBoundaryCondition(const EssentialBoundaryCondition& bc, 
                                                    const mfem::Array<int>& bc_vdofs, 
                                                    mfem::BlockVector& x, 
                                                    const double factor = 1.) const;
        
        // Apply an essential boundary condition defined at a point 
        // Returns the VDof of the applied boundary essential boundary condition
        const int ApplyPointEssentialBoundaryCondition(const EssentialBoundaryCondition& bc, 
                                                        mfem::BlockVector& x, 
                                                        const double factor = 1.) const;

    public:
        
        CustomBlockNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces);

        // Creates and returns a SparseMatrix operator to enable use of UMFPack direct solver
        [[nodiscard]] mfem::Operator& GetGradient(const mfem::Vector& x) const override;

        // Set the essential boundary conditions 
        void SetEssentialBoundaryConditions(const std::vector<EssentialBoundaryCondition>& ess_bcs, 
                                                mfem::BlockVector& b, mfem::BlockVector& x);

        // Set the traction boundary conditions
        void SetTractionBoundaryConditions(const std::vector<TractionBoundaryCondition>& tr_bcs);

        // Update the essential boundary conditions
        void UpdateEssentialBoundaryConditions(const double factor, mfem::BlockVector& x) const;

        // Update the coefficients that define the boundary conditions 
        // in the FDMicromorphicTractionIntegrator
        void UpdateTractionBoundaryConditions(const double factor) const;

        ~CustomBlockNonlinearForm();
};

#endif 
