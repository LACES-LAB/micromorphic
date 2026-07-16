#ifndef CUSTOM_NEWTON_SOLVER_HPP
#define CUSTOM_NEWTON_SOLVER_HPP

#include "mfem.hpp"
#include "CustomNonlinearForms.hpp"

// This class builds off of the standard mfem::NewtonSolver by enabling stepping,
// always inverting the update linear system with the mfem::UMFPackSolver, and
// incorporating damping into each Newton iteration to aid convergence

class CustomNewtonSolver : public mfem::NewtonSolver
{
    private:

        mutable mfem::real_t scaling_factor_ = 1.; // Used for damping Newton updates

    public:

        CustomNewtonSolver() {prec = new mfem::UMFPackSolver(); oper = nullptr;}

        void SetSolver(mfem::Solver& solver) override {MFEM_ABORT("Setting solver not supported.");}

        void SetPreconditioner(mfem::Solver& solver) override {MFEM_ABORT("Setting preconditioner not supported.");}

        // Returns the scaling factor for each Newton update
        [[nodiscard]] mfem::real_t ComputeScalingFactor(const mfem::Vector& x, const mfem::Vector& b) const override 
        {return scaling_factor_;}
        
        // Similar to NewtonSolver::Mult but does not abort for infinite norm,
        // always uses x as the initial guess, and damps update if Newton overshoots
        void Mult(const mfem::Vector& b, mfem::Vector& x) const override;

        // Applies displacement steps (for non-zero essential boundary conditions) to improve convergence
        // Overload used for the affine cases
        void SolveSteppedTotalLagrangian(const int steps, const mfem::Vector& b, mfem::Vector& x);

        // Applies displacement steps (for non-zero essential boundary conditions) to improve convergence
        // Overload used for the micromorphic cases
        void SolveSteppedTotalLagrangian(const int steps, const mfem::BlockVector& b, mfem::BlockVector& x);
        

        ~CustomNewtonSolver() {delete prec;}
};

#endif
