#ifndef CUSTOM_BLOCK_NONLINEAR_FORM_HPP
#define CUSTOM_BLOCK_NONLINEAR_FORM_HPP

#include "mfem.hpp"
#include "BoundaryCondition.hpp"
#include "CustomNonlinearFormIntegrators.hpp"
#include <vector>
#include <algorithm>
#include <memory>

class CustomNonlinearForm : public mfem::NonlinearForm
{
    private:

        // Vectors of essential and traction boundary conditions to be incrementally applied
        const std::vector<std::unique_ptr<DisplacementBC>>* ess_bcs_;
        const std::vector<std::unique_ptr<CauchyTractionBC>>* tr_bcs_;

        // Used to keep track of the traction coefficient pointers to delete them
        mutable mfem::Array<mfem::VectorCoefficient*> trac_coeffs_;

        // Flag to determine whether to append to ess_tdofs
        bool ess_tdofs_set_ = false;

    public:

        CustomNonlinearForm(mfem::FiniteElementSpace& fespace) : mfem::NonlinearForm(&fespace) {}

        // Set the essential boundary conditions 
        void SetEssentialBoundaryConditions(const std::vector<std::unique_ptr<DisplacementBC>>& ess_bcs, 
                                            mfem::Vector& b, mfem::Vector& x);

        // Set the traction boundary conditions
        void SetTractionBoundaryConditions(const std::vector<std::unique_ptr<CauchyTractionBC>>& tr_bcs);

        // Update the essential boundary conditions
        void UpdateEssentialBoundaryConditions(const double factor, mfem::Vector& x);

        // Update the coefficients that define the boundary conditions 
        // in the FDMicromorphicTractionIntegrator
        void UpdateTractionBoundaryConditions(const double factor);

        ~CustomNonlinearForm();
};

class CustomBlockNonlinearForm : public mfem::BlockNonlinearForm
{
    private:

        // Used to create a monolithic mfem::SparseMatrix operator 
        // to use with the mfem::UMFPackSolver
        mutable mfem::BlockMatrix* GradBlockMat_;
        mutable mfem::SparseMatrix* GradMonoMat_;
        
        // Vectors of essential and traction boundary conditions to be incrementally applied
        const std::vector<std::unique_ptr<EssentialBC>>* ess_bcs_;
        const std::vector<std::unique_ptr<TractionBC>>* tr_bcs_;

        // Used to keep track of the traction coefficient pointers to delete them
        mfem::Array<mfem::Array<mfem::VectorCoefficient*>*> trac_coeffs_;

        // Flag to determine whether to append to ess_tdofs
        bool ess_tdofs_set_ = false;

    public:
        
        CustomBlockNonlinearForm(mfem::Array<mfem::FiniteElementSpace*> &fespaces);

        // Creates and returns a SparseMatrix operator to enable use of UMFPack direct solver
        [[nodiscard]] mfem::Operator& GetGradient(const mfem::Vector& x) const override;

        // Set the essential boundary conditions 
        void SetEssentialBoundaryConditions(const std::vector<std::unique_ptr<EssentialBC>>& ess_bcs, 
                                            mfem::BlockVector& b, mfem::BlockVector& x);

        // Set the traction boundary conditions
        void SetTractionBoundaryConditions(const std::vector<std::unique_ptr<TractionBC>>& tr_bcs);

        // Update the essential boundary conditions
        void UpdateEssentialBoundaryConditions(const double factor, mfem::BlockVector& x);

        // Update the coefficients that define the boundary conditions 
        // in the FDMicromorphicTractionIntegrator
        void UpdateTractionBoundaryConditions(const double factor);

        ~CustomBlockNonlinearForm();
};

#endif 
