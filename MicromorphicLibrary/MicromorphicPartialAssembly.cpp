#include "MicromorphicIntegrator.hpp"
 
 void MicromorphicIntegrator::AssemblePA(const mfem::FiniteElementSpace& fes)
 {
    MFEM_VERIFY(fes.GetOrdering() == mfem::Ordering::byNODES, "Micromorphic PA only implemented for byNODES ordering.");
    
    trial_fespace_ = &fes;
    test_fespace_ = &fes;

    const auto Trans = trial_fespace_->GetElementTransformation(0); // Assumes that all elements are the same
    const int IntegrationOrder = 2*Trans->OrderGrad(trial_fespace_->GetFE(0)); // Assumes that all elements are the same
    auto IntRule = &mfem::IntRules.Get(Trans->GetGeometryType(), IntegrationOrder);

    int vdim = trial_fespace_->GetVDim();
    int dim = trial_fespace_->GetMesh()->SpaceDimension();

    q_space_.reset(new mfem::QuadratureSpace(*trial_fespace_->GetMesh(), *IntRule)); // Valid only when the mesh has one element type
    q_vec_D_.reset(new mfem::QuadratureFunction(*q_space_, vdim*dim));
    b_1_cvec_.reset(new mfem::CoefficientVector(b_1_, *q_space_, mfem::CoefficientStorage::FULL));
    b_2_cvec_.reset(new mfem::CoefficientVector(b_2_, *q_space_, mfem::CoefficientStorage::FULL));
    b_3_cvec_.reset(new mfem::CoefficientVector(b_3_, *q_space_, mfem::CoefficientStorage::FULL));

    if (block_ == Block::TopLeft)
    {
        Lambda_cvec_.reset(new mfem::CoefficientVector(Lambda_, *q_space_, mfem::CoefficientStorage::FULL));
        Mu_cvec_.reset(new mfem::CoefficientVector(Mu_, *q_space_, mfem::CoefficientStorage::FULL));
        g_1_cvec_.reset(new mfem::CoefficientVector(g_1_, *q_space_, mfem::CoefficientStorage::FULL));
        g_2_cvec_.reset(new mfem::CoefficientVector(g_2_, *q_space_, mfem::CoefficientStorage::FULL));
    }
    else if (block_ == Block::BottomRight)
    {
        A_1_cvec_.reset(new mfem::CoefficientVector(A_1_, *q_space_, mfem::CoefficientStorage::FULL));
        A_2_cvec_.reset(new mfem::CoefficientVector(A_2_, *q_space_, mfem::CoefficientStorage::FULL));
        A_3_cvec_.reset(new mfem::CoefficientVector(A_3_, *q_space_, mfem::CoefficientStorage::FULL));
        A_4_cvec_.reset(new mfem::CoefficientVector(A_4_, *q_space_, mfem::CoefficientStorage::FULL));
        A_5_cvec_.reset(new mfem::CoefficientVector(A_5_, *q_space_, mfem::CoefficientStorage::FULL));
        A_8_cvec_.reset(new mfem::CoefficientVector(A_8_, *q_space_, mfem::CoefficientStorage::FULL));
        A_10_cvec_.reset(new mfem::CoefficientVector(A_10_, *q_space_, mfem::CoefficientStorage::FULL));
        A_11_cvec_.reset(new mfem::CoefficientVector(A_11_, *q_space_, mfem::CoefficientStorage::FULL));
        A_13_cvec_.reset(new mfem::CoefficientVector(A_13_, *q_space_, mfem::CoefficientStorage::FULL));
        A_14_cvec_.reset(new mfem::CoefficientVector(A_14_, *q_space_, mfem::CoefficientStorage::FULL));
        A_15_cvec_.reset(new mfem::CoefficientVector(A_15_, *q_space_, mfem::CoefficientStorage::FULL));

        q_vec_N_.reset(new mfem::QuadratureFunction(*q_space_, vdim));
    }
    else {MFEM_ABORT("BilinearForm must be initialized with Block::TopLeft or Block::BottomRight.");}

    // DofToQuad::LEXICOGRAPHIC_FULL assumes quad elements and only one type over the mesh
    maps_ = &trial_fespace_->GetFE(0)->GetDofToQuad(*IntRule, mfem::DofToQuad::LEXICOGRAPHIC_FULL);
    geom_ = trial_fespace_->GetMesh()->GetGeometricFactors(*IntRule, mfem::GeometricFactors::JACOBIANS);
 }

 void MicromorphicIntegrator::AssemblePA(const mfem::FiniteElementSpace& trial_fes, const mfem::FiniteElementSpace& test_fes)
 {
    MFEM_VERIFY(trial_fes.GetOrdering() == mfem::Ordering::byNODES, "Micromorphic PA only implemented for byNODES ordering.");
    MFEM_VERIFY(test_fes.GetOrdering() == mfem::Ordering::byNODES, "Micromorphic PA only implemented for byNODES ordering.");
    
    trial_fespace_ = &trial_fes;
    test_fespace_ = &test_fes;

    const auto TrialTrans = trial_fespace_->GetElementTransformation(0); // Assumes that all elements are the same
    const int TrialIntegrationOrder = 2*TrialTrans->OrderGrad(trial_fespace_->GetFE(0)); // Assumes that all elements are the same
    const auto TestTrans = test_fespace_->GetElementTransformation(0); // Assumes that all elements are the same
    const int TestIntegrationOrder = 2*TestTrans->OrderGrad(test_fespace_->GetFE(0)); // Assumes that all elements are the same
    const int IntegrationOrder = TrialIntegrationOrder >= TestIntegrationOrder ? TrialIntegrationOrder : TestIntegrationOrder;
    auto IntRule = &mfem::IntRules.Get(TrialTrans->GetGeometryType(), IntegrationOrder);

    q_space_.reset(new mfem::QuadratureSpace(*trial_fespace_->GetMesh(), *IntRule)); // Valid only when the mesh has one element type
   
    b_1_cvec_.reset(new mfem::CoefficientVector(b_1_, *q_space_, mfem::CoefficientStorage::FULL));
    b_2_cvec_.reset(new mfem::CoefficientVector(b_2_, *q_space_, mfem::CoefficientStorage::FULL));
    b_3_cvec_.reset(new mfem::CoefficientVector(b_3_, *q_space_, mfem::CoefficientStorage::FULL));
    g_1_cvec_.reset(new mfem::CoefficientVector(g_1_, *q_space_, mfem::CoefficientStorage::FULL));
    g_2_cvec_.reset(new mfem::CoefficientVector(g_2_, *q_space_, mfem::CoefficientStorage::FULL));

    const int vdim = trial_fespace_->GetVDim();
    const int dim = trial_fespace_->GetMesh()->SpaceDimension();

    if (block_ == Block::TopRight) {q_vec_N_.reset(new mfem::QuadratureFunction(*q_space_, vdim));}
    else if (block_ == Block::BottomLeft) {q_vec_D_.reset(new mfem::QuadratureFunction(*q_space_, vdim*dim));}
    else {MFEM_ABORT("MixedBilinearForm must be initialized with Block::TopRight or Block::BottomLeft.");}

    maps_ = &test_fespace_->GetFE(0)->GetDofToQuad(*IntRule, mfem::DofToQuad::LEXICOGRAPHIC_FULL); // Assumes mesh of only quad-type elements
    geom_ = trial_fespace_->GetMesh()->GetGeometricFactors(*IntRule, mfem::GeometricFactors::JACOBIANS);
 }

void MicromorphicIntegrator::AddMultPA(const mfem::Vector &x, mfem::Vector &y) const
{
    const int ndofs = test_fespace_->GetFE(0)->GetDof(); // Assume all elements are the type and order
    
    switch (trial_fespace_->GetMesh()->SpaceDimension())
    {
        case 2:
            switch (block_)
            {
                case Block::TopLeft:
                    MicromorphicTopLeftAddMultPA<2>(ndofs, *trial_fespace_, *Lambda_cvec_, *Mu_cvec_, *b_1_cvec_, *b_2_cvec_,
                                                    *b_3_cvec_, *g_1_cvec_, *g_2_cvec_, *geom_, *maps_, *q_vec_D_, x, y);
                    break;
                case Block::TopRight:
                    MicromorphicTopRightAddMultPA<2>(ndofs, *trial_fespace_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *g_1_cvec_, 
                                                        *g_2_cvec_, *geom_, *maps_, *q_vec_N_, x, y);
                    break;
                case Block::BottomLeft:
                    MicromorphicBottomLeftAddMultPA<2>(ndofs, *trial_fespace_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *g_1_cvec_, 
                                                        *g_2_cvec_, *geom_, *maps_, *q_vec_D_, x, y);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAddMultPA<2>(ndofs, *trial_fespace_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *A_1_cvec_, 
                                                        *A_2_cvec_, *A_3_cvec_, *A_4_cvec_, *A_5_cvec_, *A_8_cvec_, *A_10_cvec_,
                                                        *A_11_cvec_, *A_13_cvec_, *A_14_cvec_, *A_15_cvec_, *geom_, *maps_, *q_vec_D_, 
                                                        *q_vec_N_, x, y);
                    break;
                default:
                    MFEM_ABORT("Block must be specified.");
            }
            break;
        case 3:
            switch (block_)
            {
                case Block::TopLeft:
                    MicromorphicTopLeftAddMultPA<3>(ndofs, *trial_fespace_, *Lambda_cvec_, *Mu_cvec_, *b_1_cvec_, *b_2_cvec_,
                                                    *b_3_cvec_, *g_1_cvec_, *g_2_cvec_, *geom_, *maps_, *q_vec_D_, x, y);
                    break;
                case Block::TopRight:
                    MicromorphicTopRightAddMultPA<3>(ndofs, *trial_fespace_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *g_1_cvec_, 
                                                        *g_2_cvec_, *geom_, *maps_, *q_vec_N_, x, y);
                    break;
                case Block::BottomLeft:
                    MicromorphicBottomLeftAddMultPA<3>(ndofs, *trial_fespace_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *g_1_cvec_, 
                                                        *g_2_cvec_, *geom_, *maps_, *q_vec_D_, x, y);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAddMultPA<3>(ndofs, *trial_fespace_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *A_1_cvec_, 
                                                        *A_2_cvec_, *A_3_cvec_, *A_4_cvec_, *A_5_cvec_, *A_8_cvec_, *A_10_cvec_,
                                                        *A_11_cvec_, *A_13_cvec_, *A_14_cvec_, *A_15_cvec_, *geom_, *maps_, *q_vec_D_, 
                                                        *q_vec_N_, x, y);
                    break;
                default:
                    MFEM_ABORT("Block must be specified.");
            }
            break;
        default:
            MFEM_ABORT("Only dimensions 2 and 3 supported.");
    }
}

void MicromorphicIntegrator::AssembleDiagonalPA(mfem::Vector &diag)
{
    int vdim = trial_fespace_->GetVDim();
    int dim = trial_fespace_->GetMesh()->SpaceDimension();
    int ndofs = trial_fespace_->GetFE(0)->GetDof(); // Assume all elements are the type and order
    
    // May be allocating too much
    q_vec_D_->SetVDim(dim*dim*vdim); // dim for each shape function derivative and vdim for the number of vdofs

    if (block_ == Block::BottomRight)
    {
        q_vec_N_->SetVDim(vdim);
    }

    switch (dim)
    {
        case 2:
            switch (block_)
            {
                case Block::TopLeft:
                    MicromorphicTopLeftAssembleDiagonalPA<2>(ndofs, *Lambda_cvec_, *Mu_cvec_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, 
                                                                *g_1_cvec_, *g_2_cvec_, *geom_, *maps_, *q_vec_D_, diag);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAssembleDiagonalPA<2>(ndofs, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *A_1_cvec_, *A_2_cvec_, 
                                                                    *A_3_cvec_, *A_4_cvec_, *A_5_cvec_, *A_8_cvec_, *A_10_cvec_,
                                                                    *A_11_cvec_, *A_13_cvec_, *A_14_cvec_, *A_15_cvec_, *geom_, 
                                                                    *maps_, *q_vec_D_, *q_vec_N_, diag);
                    break;
                default:
                    MFEM_ABORT("AssembleDiagonalPA only valid for Block::TopLeft and Block::BottomRight");
            }
            break;
        case 3:
            switch (block_)
            {
                case Block::TopLeft:
                    MicromorphicTopLeftAssembleDiagonalPA<3>(ndofs, *Lambda_cvec_, *Mu_cvec_, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, 
                                                                *g_1_cvec_, *g_2_cvec_, *geom_, *maps_, *q_vec_D_, diag);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAssembleDiagonalPA<3>(ndofs, *b_1_cvec_, *b_2_cvec_, *b_3_cvec_, *A_1_cvec_, *A_2_cvec_, 
                                                                    *A_3_cvec_, *A_4_cvec_, *A_5_cvec_, *A_8_cvec_, *A_10_cvec_,
                                                                    *A_11_cvec_, *A_13_cvec_, *A_14_cvec_, *A_15_cvec_, *geom_, 
                                                                    *maps_, *q_vec_D_, *q_vec_N_, diag);
                    break;
                default:
                    MFEM_ABORT("AssembleDiagonalPA only valid for Block::TopLeft and Block::BottomRight");
            }
        default:
            MFEM_ABORT("Only dimensions 2 and 3 supported.");
    }
}
