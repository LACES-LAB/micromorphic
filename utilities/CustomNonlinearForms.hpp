#ifndef CUSTOM_BLOCK_NONLINEAR_FORM_HPP
#define CUSTOM_BLOCK_NONLINEAR_FORM_HPP

#include "mfem.hpp"
#include "BoundaryCondition.hpp"
#include "CustomNonlinearFormIntegrators.hpp"
#include <vector>
#include <algorithm>

class CustomNonlinearForm : public mfem::NonlinearForm
{
    private:

        CustomNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces);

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
};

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

        // Used to keep track of the traction coefficient pointers to delete them
        mutable mfem::Array<mfem::Array<mfem::VectorCoefficient*>*> trac_coeffs_;
        
        // Keep track of boundary condition types for each attribute (traction BCs only)
        mutable mfem::Array<mfem::Array<BCType>*> attr_bc_types_;

        // Flag to determine whether to append to ess_tdofs
        bool ess_tdofs_set_ = false;
        
        // Apply an essential boundary condition defined at a point 
        // Returns the vdof(s) of the applied boundary essential boundary condition
        const mfem::Array<int> ApplyPointEssentialBoundaryCondition(const EssentialBoundaryCondition& bc, 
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
