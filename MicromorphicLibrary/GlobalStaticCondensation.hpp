#ifndef GLOBALSTATICCONDENSATION_HPP
#define GLOBALSTATICCONDENSATION_HPP

#include "mfem.hpp"

class GlobalStaticCondensation
{
    private:

        // Global linear system
        mfem::SparseMatrix* A_; // Not owned
        mfem::SparseMatrix A_cond_;
        mfem::Vector* x_; // Not owned
        mfem::Vector x_cond_;
        mfem::Vector* b_; // Not owned
        mfem::Vector b_cond_;

        // Condensed system
        mfem::SparseMatrix* B_; // Not owned
        mfem::SparseMatrix B_cond_;
        mfem::Vector* r_; // Not owned
        mfem::Vector r_cond_;

        // Essential VDof information
        mfem::Array<int> BlockOffsets_;
        mfem::Array<int> bc_marker_list_;
        mfem::Array<int> bc_count_;

    public:

        // Default constructor only
        GlobalStaticCondensation() {}

        // Add the global linear system to be condensed
        void AddGlobalLinearSystem(mfem::SparseMatrix* const A, mfem::Vector* const x, mfem::Vector* const b);
        
        // Add the block offsets (if dealing with a mixed finite element problem)
        void AddBlockOffsets(const mfem::Array<int>& BlockOffsets);

        // Add the boundary condition VDofs. If not solving a mixed problem leave block = 0.
        void AddBoundaryConditionVDofs(const mfem::Array<int>& VDofs, const int block = 0);

        // Eliminate essential boundary conditions from the global linear system
        void CondenseGlobalLinearSystem();

        // Regularize the condensed linear system to improve convergence
        void RegularizeCondensedMatrix(double perturbation);

        // Broadcast the condensed solution vector onto the global solution vector 
        void RecoverGlobalSolution();

        // Add a constraint system for weak boundary condition imposition
        void AddConstraintSystem(mfem::SparseMatrix* const B, mfem::Vector* const r);

        // Condense the weak boundary condition constraint system
        void CondenseConstraintSystem();
        
        [[nodiscard]] mfem::SparseMatrix& GetStiffnessMatrix() noexcept {return A_cond_;}

        [[nodiscard]] mfem::Vector& GetSolutionVector() noexcept {return x_cond_;}

        [[nodiscard]] mfem::Vector& GetRightHandSideVector() noexcept {return b_cond_;}

        [[nodiscard]] mfem::SparseMatrix& GetConstraintMatrix() noexcept {return B_cond_;}

        [[nodiscard]] mfem::Vector& GetRightHandSideConstraintVector() noexcept {return r_cond_;}

        ~GlobalStaticCondensation() {}
};

#endif 
