#include "CustomNewtonSolver.hpp"

CustomNewtonSolver::CustomNewtonSolver(const bool use_best_UMF_ordering)
{
    auto umf = new mfem::UMFPackSolver(true);
    if (use_best_UMF_ordering) {umf->Control[UMFPACK_ORDERING_BEST];}
    prec = umf;
    oper = nullptr;
}

void CustomNewtonSolver::Mult(const mfem::Vector& b, mfem::Vector& x) const
{
    MFEM_VERIFY(oper != nullptr, "the Operator is not set (use SetOperator).");
    const bool have_b = (b.Size() == Height());
    converged = false;

    mfem::Vector y = x; // y will hold the solution from the previous Newton step

    oper->Mult(x, r); // Compute the residual

    if (have_b)
    {
        r -= b;
    }

    mfem::real_t norm0 = Norm(r);
    mfem::real_t norm = norm0;
    mfem::real_t norm_y = norm0;
    mfem::real_t norm_goal = std::max(rel_tol*norm, abs_tol);

    // x_{i+1} = x_i - [DF(x_i)]^{-1} [F(x_i)-b]
    for (int it=0; true; it++)
    {   
        if (print_options.iterations)
        {
            mfem::out << "Newton iteration " << it << " : ||r|| = " << norm;
            if (it > 0)
            {
                mfem::out << ", ||r||/||r_0|| = " << norm/norm0;
            }
            mfem::out << ", scaling factor : " << scaling_factor_ << '\n';
        }

        if (it >= max_iter) {break;} // Solution did not converge 
        else if (norm <= norm_goal) {converged = true; break;} // Solution has converged

        grad = &oper->GetGradient(x);
        prec->SetOperator(*grad);
        prec->Mult(r, c); // c = [DF(x_i)]^{-1} [F(x_i)-b]

        const mfem::real_t c_scale = ComputeScalingFactor(x, b);
        add(x, -c_scale, c, x); // Update the solution

        oper->Mult(x, r); // Compute the i+1 residual
        
        if (have_b)
        {
            r -= b;
        }
        
        norm = Norm(r);
        
        if ((!mfem::IsFinite(norm) || (norm > norm_y)) && (it > 0))
        {
            x = y; // Roll back solution vector
            norm = norm_y;
            scaling_factor_ /= 2.;
        }
        else 
        {
            y = x; // Update stored solution from this step
            norm_y = norm;
            scaling_factor_ = 1.;
        }
    }
}

void CustomNewtonSolver::SolveSteppedTotalLagrangian(const int steps, const mfem::Vector& b, mfem::Vector& x)
{
    MFEM_VERIFY(steps > 0, "Steps must be greater than 0.");

    auto* cnf = dynamic_cast<CustomNonlinearForm*>(const_cast<mfem::Operator*>(oper));

    for (int i=0; i<steps; i++)
    {
        if (print_options.iterations) 
        {
            mfem::out << "solving step " << (i+1) << " out of " << steps << "\n";
        }
        
        converged = false;
        double factor = (i+1.)/static_cast<double>(steps);
        
        // UpdateTractionBoundaryConditions does nothing if no traction boundary conditions are set
        cnf->UpdateEssentialBoundaryConditions(factor, x);
        cnf->UpdateTractionBoundaryConditions(factor); 
        Mult(b, x);
        
        if (!converged) 
        {
            MFEM_ABORT("Load stepping failed at step " + std::to_string(i+1) + " out of " + std::to_string(steps));
        }
    }
}


void CustomNewtonSolver::SolveSteppedTotalLagrangian(const int steps, const mfem::BlockVector& b, mfem::BlockVector& x)
{
    MFEM_VERIFY(steps > 0, "Steps must be greater than 0.");

    auto* cbnf = dynamic_cast<CustomBlockNonlinearForm*>(const_cast<mfem::Operator*>(oper));

    for (int i=0; i<steps; i++)
    {
        if (print_options.iterations) 
        {
            mfem::out << "solving step " << (i+1) << " out of " << steps << "\n";
        }
        
        converged = false;
        double factor = (i+1.)/static_cast<double>(steps);
        
        // UpdateTractionBoundaryConditions does nothing if no traction boundary conditions are set
        cbnf->UpdateEssentialBoundaryConditions(factor, x);
        cbnf->UpdateTractionBoundaryConditions(factor); 
        Mult(b, x);
        
        if (!converged) 
        {
            MFEM_ABORT("Load stepping failed at step " + std::to_string(i+1) + " out of " + std::to_string(steps));
        }
    }
}
