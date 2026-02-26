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

    using CV = mfem::CoefficientVector;
    using CS = mfem::CoefficientStorage;

    q_space_.reset(new mfem::QuadratureSpace(*trial_fespace_->GetMesh(), *IntRule)); // Valid only when the mesh has one element type
    qvec_D_.reset(new mfem::QuadratureFunction(*q_space_, vdim*dim));
    b1_cvec_.reset(new CV(material_->GetMatProp("b1"), *q_space_, CS::FULL));
    b2_cvec_.reset(new CV(material_->GetMatProp("b2"), *q_space_, CS::FULL));
    b3_cvec_.reset(new CV(material_->GetMatProp("b3"), *q_space_, CS::FULL));

    if (block_ == Block::TopLeft)
    {
        Lambda_cvec_.reset(new CV(material_->GetMatProp("lambda"), *q_space_, CS::FULL));
        Mu_cvec_.reset(new CV(material_->GetMatProp("mu"), *q_space_, CS::FULL));
        g1_cvec_.reset(new CV(material_->GetMatProp("g1"), *q_space_, CS::FULL));
        g2_cvec_.reset(new CV(material_->GetMatProp("g2"), *q_space_, CS::FULL));
    }
    else if (block_ == Block::BottomRight)
    {
        A1_cvec_.reset(new CV(material_->GetMatProp("A1"), *q_space_, CS::FULL));
        A2_cvec_.reset(new CV(material_->GetMatProp("A2"), *q_space_, CS::FULL));
        A3_cvec_.reset(new CV(material_->GetMatProp("A3"), *q_space_, CS::FULL));
        A4_cvec_.reset(new CV(material_->GetMatProp("A4"), *q_space_, CS::FULL));
        A5_cvec_.reset(new CV(material_->GetMatProp("A5"), *q_space_, CS::FULL));
        A8_cvec_.reset(new CV(material_->GetMatProp("A8"), *q_space_, CS::FULL));
        A10_cvec_.reset(new CV(material_->GetMatProp("A10"), *q_space_, CS::FULL));
        A11_cvec_.reset(new CV(material_->GetMatProp("A11"), *q_space_, CS::FULL));
        A13_cvec_.reset(new CV(material_->GetMatProp("A13"), *q_space_, CS::FULL));
        A14_cvec_.reset(new CV(material_->GetMatProp("A14"), *q_space_, CS::FULL));
        A15_cvec_.reset(new CV(material_->GetMatProp("A15"), *q_space_, CS::FULL));

        qvec_N_.reset(new mfem::QuadratureFunction(*q_space_, vdim));
    }
    else {MFEM_ABORT("BilinearForm must be initialized with Block::TopLeft or Block::BottomRight.");}

    // DofToQuad::LEXICOGRAPHIC_FULL assumes quad or hex elements and only one type over the mesh
    maps_ = &trial_fespace_->GetFE(0)->GetDofToQuad(*IntRule, mfem::DofToQuad::LEXICOGRAPHIC_FULL);
    geom_ = trial_fespace_->GetMesh()->GetGeometricFactors(*IntRule, mfem::GeometricFactors::JACOBIANS);
 }

 void MicromorphicIntegrator::AssemblePA(const mfem::FiniteElementSpace& trial_fes, const mfem::FiniteElementSpace& test_fes)
 {
    MFEM_VERIFY(trial_fes.GetOrdering() == mfem::Ordering::byNODES, "Micromorphic PA only implemented for byNODES ordering.");
    MFEM_VERIFY(test_fes.GetOrdering() == mfem::Ordering::byNODES, "Micromorphic PA only implemented for byNODES ordering.");
    
    trial_fespace_ = &trial_fes;
    test_fespace_ = &test_fes;

    // Integration rule established assuming all elements are the same
    const auto TrialTrans = trial_fespace_->GetElementTransformation(0);
    const int TrialIntegrationOrder = 2*TrialTrans->OrderGrad(trial_fespace_->GetFE(0));
    const auto TestTrans = test_fespace_->GetElementTransformation(0);
    const int TestIntegrationOrder = 2*TestTrans->OrderGrad(test_fespace_->GetFE(0));
    const int IntegrationOrder = TrialIntegrationOrder >= TestIntegrationOrder ? TrialIntegrationOrder : TestIntegrationOrder;
    auto IntRule = &mfem::IntRules.Get(TrialTrans->GetGeometryType(), IntegrationOrder);

    q_space_.reset(new mfem::QuadratureSpace(*trial_fespace_->GetMesh(), *IntRule)); // Valid only when the mesh has one element type
   
    using CV = mfem::CoefficientVector;
    using CS = mfem::CoefficientStorage;

    b1_cvec_.reset(new CV(material_->GetMatProp("b1"), *q_space_, CS::FULL));
    b2_cvec_.reset(new CV(material_->GetMatProp("b2"), *q_space_, CS::FULL));
    b3_cvec_.reset(new CV(material_->GetMatProp("b3"), *q_space_, CS::FULL));
    g1_cvec_.reset(new CV(material_->GetMatProp("g1"), *q_space_, CS::FULL));
    g2_cvec_.reset(new CV(material_->GetMatProp("g2"), *q_space_, CS::FULL));

    const int vdim = trial_fespace_->GetVDim();
    const int dim = trial_fespace_->GetMesh()->SpaceDimension();

    if (block_ == Block::TopRight) {qvec_N_.reset(new mfem::QuadratureFunction(*q_space_, vdim));}
    else if (block_ == Block::BottomLeft) {qvec_D_.reset(new mfem::QuadratureFunction(*q_space_, vdim*dim));}
    else {MFEM_ABORT("MixedBilinearForm must be initialized with Block::TopRight or Block::BottomLeft.");}

    maps_ = &test_fespace_->GetFE(0)->GetDofToQuad(*IntRule, mfem::DofToQuad::LEXICOGRAPHIC_FULL); // Assumes mesh of only quad/hex elements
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
                    MicromorphicTopLeftAddMultPA<2>(ndofs, *trial_fespace_, *Lambda_cvec_, *Mu_cvec_, *b1_cvec_, *b2_cvec_,
                                                    *b3_cvec_, *g1_cvec_, *g2_cvec_, *geom_, *maps_, *qvec_D_, x, y);
                    break;
                case Block::TopRight:
                    MicromorphicTopRightAddMultPA<2>(ndofs, *trial_fespace_, *b1_cvec_, *b2_cvec_, *b3_cvec_, *g1_cvec_, 
                                                        *g2_cvec_, *geom_, *maps_, *qvec_N_, x, y);
                    break;
                case Block::BottomLeft:
                    MicromorphicBottomLeftAddMultPA<2>(ndofs, *trial_fespace_, *b1_cvec_, *b2_cvec_, *b3_cvec_, *g1_cvec_, 
                                                        *g2_cvec_, *geom_, *maps_, *qvec_D_, x, y);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAddMultPA<2>(ndofs, *trial_fespace_, *b1_cvec_, *b2_cvec_, *b3_cvec_, *A1_cvec_, 
                                                        *A2_cvec_, *A3_cvec_, *A4_cvec_, *A5_cvec_, *A8_cvec_, *A10_cvec_,
                                                        *A11_cvec_, *A13_cvec_, *A14_cvec_, *A15_cvec_, *geom_, *maps_, *qvec_D_, 
                                                        *qvec_N_, x, y);
                    break;
                default:
                    MFEM_ABORT("Block must be specified.");
            }
            break;
        case 3:
            switch (block_)
            {
                case Block::TopLeft:
                    MicromorphicTopLeftAddMultPA<3>(ndofs, *trial_fespace_, *Lambda_cvec_, *Mu_cvec_, *b1_cvec_, *b2_cvec_,
                                                    *b3_cvec_, *g1_cvec_, *g2_cvec_, *geom_, *maps_, *qvec_D_, x, y);
                    break;
                case Block::TopRight:
                    MicromorphicTopRightAddMultPA<3>(ndofs, *trial_fespace_, *b1_cvec_, *b2_cvec_, *b3_cvec_, *g1_cvec_, 
                                                        *g2_cvec_, *geom_, *maps_, *qvec_N_, x, y);
                    break;
                case Block::BottomLeft:
                    MicromorphicBottomLeftAddMultPA<3>(ndofs, *trial_fespace_, *b1_cvec_, *b2_cvec_, *b3_cvec_, *g1_cvec_, 
                                                        *g2_cvec_, *geom_, *maps_, *qvec_D_, x, y);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAddMultPA<3>(ndofs, *trial_fespace_, *b1_cvec_, *b2_cvec_, *b3_cvec_, *A1_cvec_, 
                                                        *A2_cvec_, *A3_cvec_, *A4_cvec_, *A5_cvec_, *A8_cvec_, *A10_cvec_,
                                                        *A11_cvec_, *A13_cvec_, *A14_cvec_, *A15_cvec_, *geom_, *maps_, *qvec_D_, 
                                                        *qvec_N_, x, y);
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
    
    qvec_D_->SetVDim(dim*dim*vdim); // dim for each shape function derivative and vdim for the number of vdofs per node

    if (block_ == Block::BottomRight)
    {
        qvec_N_->SetVDim(vdim);
    }

    switch (dim)
    {
        case 2:
            switch (block_)
            {
                case Block::TopLeft:
                    MicromorphicTopLeftAssembleDiagonalPA<2>(ndofs, *Lambda_cvec_, *Mu_cvec_, *b1_cvec_, *b2_cvec_, *b3_cvec_, 
                                                                *g1_cvec_, *g2_cvec_, *geom_, *maps_, *qvec_D_, diag);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAssembleDiagonalPA<2>(ndofs, *b1_cvec_, *b2_cvec_, *b3_cvec_, *A1_cvec_, *A2_cvec_, 
                                                                    *A3_cvec_, *A4_cvec_, *A5_cvec_, *A8_cvec_, *A10_cvec_,
                                                                    *A11_cvec_, *A13_cvec_, *A14_cvec_, *A15_cvec_, *geom_, 
                                                                    *maps_, *qvec_D_, *qvec_N_, diag);
                    break;
                default:
                    MFEM_ABORT("AssembleDiagonalPA only valid for Block::TopLeft and Block::BottomRight");
            }
            break;
        case 3:
            switch (block_)
            {
                case Block::TopLeft:
                    MicromorphicTopLeftAssembleDiagonalPA<3>(ndofs, *Lambda_cvec_, *Mu_cvec_, *b1_cvec_, *b2_cvec_, *b3_cvec_, 
                                                                *g1_cvec_, *g2_cvec_, *geom_, *maps_, *qvec_D_, diag);
                    break;
                case Block::BottomRight:
                    MicromorphicBottomRightAssembleDiagonalPA<3>(ndofs, *b1_cvec_, *b2_cvec_, *b3_cvec_, *A1_cvec_, *A2_cvec_, 
                                                                    *A3_cvec_, *A4_cvec_, *A5_cvec_, *A8_cvec_, *A10_cvec_,
                                                                    *A11_cvec_, *A13_cvec_, *A14_cvec_, *A15_cvec_, *geom_, 
                                                                    *maps_, *qvec_D_, *qvec_N_, diag);
                    break;
                default:
                    MFEM_ABORT("AssembleDiagonalPA only valid for Block::TopLeft and Block::BottomRight");
            }
            break;
        default:
            MFEM_ABORT("Only dimensions 2 and 3 supported.");
    }
}
