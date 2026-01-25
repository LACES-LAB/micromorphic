#include "CustomNewtonSolver.hpp"

using CNS = CustomNewtonSolver;
using CBNF = CustomBlockNonlinearForm;

void CNS::Mult(const mfem::Vector& b, mfem::Vector& x) const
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

void CNS::SolveSteppedTotalLagrangian(const int steps, const mfem::BlockVector& b, mfem::BlockVector& x)
{
    auto* cbnf = dynamic_cast<const CBNF*>(oper);
    auto ess_bcs = cbnf->GetEssentialBoundaryConditions();
    auto fespaces = cbnf->GetFiniteElementSpaces();

    int n_attrs = fespaces[0]->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs);
    mfem::Array<int> temp_vdofs;
    
    double factor;
    for (int i=0; i<steps; i++)
    {
        converged = false;
        if (print_options.iterations) {mfem::out << "solving step " << (i+1) << " out of " << steps << "\n";}
        for (int j=0; j<fespaces.Size(); j++)
        {
            for (int k=0; k<ess_bcs.size(); k++)
            {
                if (ess_bcs[k].GetFiniteElementSpace() == j)
                {
                    bdr_attrs = 0;
                    bdr_attrs[ess_bcs[k].GetBoundaryAttribute()] = 1;
                    fespaces[j]->GetEssentialTrueDofs(bdr_attrs, temp_vdofs, ess_bcs[k].GetComponent());
                    factor = (i+1.)/static_cast<double>(steps);
                    
                    // Set the value(s) of the essential boundary condition
                    if (ess_bcs[k].IsConstantOnBoundaryAttribute()) 
                    {x.GetBlock(j).SetSubVector(temp_vdofs, ess_bcs[k].GetValue());}
                    else 
                    {cbnf->EvalEssentialBoundaryConditionFunc(ess_bcs[k], temp_vdofs, x, factor);}
                }
            }
        }
        Mult(b, x);
        if (!converged) {MFEM_ABORT("Load stepping failed at step" + std::to_string(i+1) + " out of " + std::to_string(steps));}
    }
}
