#include "IncrementalNewtonSolver.hpp"

void IncrementalNewtonSolver::Mult(const mfem::Vector& b, mfem::Vector& x) const
{
    MFEM_VERIFY(oper != nullptr, "the Operator is not set (use SetOperator).");

    int it;
    converged = true;
    mfem::real_t norm0, norm, norm_goal;
    const bool have_b = (b.Size() == Height());

    oper->Mult(x, r);
    
    if (have_b)
    {
        r -= b;
    }

    norm0 = norm = Norm(r);
    norm_goal = std::max(rel_tol*norm, abs_tol);
    
    if (print_options.first_and_last && !print_options.iterations)
    {
        mfem::out << "Newton iteration " << 0 << " : ||r|| = " << norm << "...\n";
    }

    // x_{i+1} = x_i - [DF(x_i)]^{-1} [F(x_i)-b]
    for (it = 0; true; it++)
    {   
        if (print_options.iterations)
        {
            mfem::out << "Newton iteration " << it << " : ||r|| = " << norm;
            if (it > 0)
            {
                mfem::out << ", ||r||/||r_0|| = " << norm/norm0;
            }
            mfem::out << '\n';
        }

        if ((it >= max_iter) || (norm/norm0 > 10.))
        {
            converged = false;
            break;
        }
        else if (norm <= norm_goal)
        {
            converged = true;
            break;
        }

        grad = &oper->GetGradient(x);
        prec->SetOperator(*grad);
        prec->Mult(r, c); // c = [DF(x_i)]^{-1} [F(x_i)-b]

        const mfem::real_t c_scale = ComputeScalingFactor(x, b);
        if (c_scale == 0.0)
        {
            converged = false;
            break;
        }
        add(x, -c_scale, c, x);

        oper->Mult(x, r);
        if (have_b)
        {
            r -= b;
        }
        norm = Norm(r);
    }
}

void IncrementalNewtonSolver::SolveIncremental(const int steps, const mfem::BlockVector& b, 
                                                mfem::BlockVector& x)
{
    // Assumes that the finite deformation micromorphic integrator was added frirst
    using BMNF = BlockMatrixNonlinearForm;
    auto* bmnf = dynamic_cast<const BMNF*>(oper);
    auto ess_bcs = bmnf->GetEssentialBoundaryConditions();
    auto fespaces = bmnf->GetFiniteElementSpaces();

    int n_attrs = fespaces[0]->GetMesh()->bdr_attributes.Max();
    mfem::Array<int> bdr_attrs(n_attrs);
    mfem::Array<int> temp_tdofs;
    
    double factor;
    for (int i=0; i<steps; i++)
    {
        std::cout << "solving step " << (i+1.) << " out of " << steps << "\n";
        for (int j=0; j<fespaces.Size(); j++)
        {
            for (int k=0; k<ess_bcs.Size(); k++)
            {
                if (ess_bcs[k].space_ == j)
                {
                    bdr_attrs = 0;
                    bdr_attrs[ess_bcs[k].bdr_attr_] = 1;
                    fespaces[j]->GetEssentialTrueDofs(bdr_attrs, temp_tdofs, ess_bcs[k].component_);
                    factor = (i+1.)/static_cast<double>(steps);
                    x.GetBlock(j).SetSubVector(temp_tdofs, factor*ess_bcs[k].value_);
                }
            }
        }
        Mult(b, x);
    }
}

void IncrementalNewtonSolver::UpdateMesh(mfem::Vector& x) const
{
    MFEM_VERIFY(u_space_ != nullptr, "Displacement finite element space must be set.");

    mfem::Mesh* mesh = u_space_->GetMesh();
    int dim = mesh->SpaceDimension();

    mfem::BlockVector& x_block = dynamic_cast<mfem::BlockVector&>(x);
    mfem::GridFunction u;
    u.MakeRef(u_space_, x_block.GetBlock(0), 0);

    mfem::VectorGridFunctionCoefficient u_coeff(&u);
    
    mfem::H1_FECollection aux_ec(1, dim, mfem::BasisType::GaussLobatto);
    mfem::FiniteElementSpace aux_space(mesh, &aux_ec, dim);

    mfem::GridFunction aux_gf(&aux_space);
    aux_gf.ProjectCoefficient(u_coeff);

    mesh->MoveVertices(aux_gf);
}
