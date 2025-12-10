#ifndef INCREMENTALNEWTONSOLVER_HPP
#define INCREMENTALNEWTONSOLVER_HPP

#include "mfem.hpp"
#include "micromorphic.hpp"

class IncrementalNewtonSolver : public mfem::NewtonSolver
{
    private:

        mfem::real_t scaling_factor_ = 1.;
        mfem::FiniteElementSpace* u_space_;

        void UpdateMesh(mfem::Vector& x) const;

    public:

        IncrementalNewtonSolver() {prec = new mfem::UMFPackSolver(); oper = nullptr; u_space_ = nullptr;}

        void SetSolver(mfem::Solver& solver) override {MFEM_ABORT("Setting solver not supported.");}

        void SetPreconditioner(mfem::Solver& solver) override {MFEM_ABORT("Setting preconditioner not supported.");}

        // Set the scaling factor for each Newton update
        void SetScalingFactor(const mfem::real_t factor) {scaling_factor_ = factor;}

        // Used to updating the mesh node locations
        void SetDisplacementFiniteElementSpace(mfem::FiniteElementSpace* u_space) {u_space_ = u_space;}

        // Returns the scaling factor for each Newton update
        mfem::real_t ComputeScalingFactor(const mfem::Vector& x, const mfem::Vector& b) const override 
        {return scaling_factor_;}
        
        // Similar to NewtonSolver::Mult but does not abort for infinite norm and always 
        // uses x as the initial guess
        void Mult(const mfem::Vector& b, mfem::Vector& x) const override;

        // Incrementally applies scaled mapping and nonlinearity to improve convergence
        void SolveIncremental(const int steps, const mfem::BlockVector& b, mfem::BlockVector& x);

        ~IncrementalNewtonSolver() {delete prec;}

};

#endif
