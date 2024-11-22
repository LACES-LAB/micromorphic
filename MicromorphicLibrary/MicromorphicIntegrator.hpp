#ifndef MICROMORPHICINTEGRATOR_HPP
#define MICROMORPHICINTEGRATOR_HPP

#include "mfem.hpp"
#include "MicromorphicPartialAssemblyKernels.hpp"
#include <memory>

enum Block
{
    TopLeft,
    TopRight,
    BottomLeft,
    BottomRight
};

class MicromorphicIntegrator : public mfem::BilinearFormIntegrator
{
    private:

        // Material properties
        mfem::Coefficient *Lambda_, *Mu_;
        mfem::Coefficient *b_1_, *b_2_, *b_3_;
        mfem::Coefficient *g_1_, *g_2_;
        mfem::Coefficient *A_1_, *A_2_, *A_3_, *A_4_, *A_5_, *A_8_;
        mfem::Coefficient *A_10_, *A_11_, *A_13_, *A_14_, *A_15_;

        // Block of the matrix 
        Block block_;
 
        // Auxiliary matrices and vectors for shape functions
        mfem::DenseMatrix dNdeta_, dNdx_;
        mfem::Vector N_;

        // Pointers required for partial assembly
        const mfem::DofToQuad *maps_;       
        const mfem::GeometricFactors *geom_; 
        const mfem::FiniteElementSpace *trial_fespace_;
        const mfem::FiniteElementSpace *test_fespace_;
        std::unique_ptr<mfem::QuadratureSpace> q_space_;
        std::unique_ptr<mfem::QuadratureFunction> q_vec_D_, q_vec_N_; // D = derivatives, N = values

        // Material properties for partial assembly
        std::unique_ptr<mfem::CoefficientVector> Lambda_cvec_, Mu_cvec_; 
        std::unique_ptr<mfem::CoefficientVector> b_1_cvec_, b_2_cvec_, b_3_cvec_;
        std::unique_ptr<mfem::CoefficientVector> g_1_cvec_, g_2_cvec_;
        std::unique_ptr<mfem::CoefficientVector> A_1_cvec_, A_2_cvec_, A_3_cvec_, A_4_cvec_;
        std::unique_ptr<mfem::CoefficientVector> A_5_cvec_, A_8_cvec_, A_10_cvec_, A_11_cvec_;
        std::unique_ptr<mfem::CoefficientVector> A_13_cvec_, A_14_cvec_, A_15_cvec_;

    public:

        // Constructor for Block::TopLeft
        MicromorphicIntegrator(mfem::Coefficient& Lambda, mfem::Coefficient& Mu, mfem::Coefficient& b_1,
                                mfem::Coefficient& b_2, mfem::Coefficient& b_3, mfem::Coefficient& g_1,
                                mfem::Coefficient& g_2, Block block);

        // Constructor for Block::TopRight and Block::BottomLeft
        MicromorphicIntegrator(mfem::Coefficient& b_1, mfem::Coefficient& b_2, mfem::Coefficient& b_3, 
                                mfem::Coefficient& g_1, mfem::Coefficient& g_2, Block block);

        // Constructor for Block::BottomRight
        MicromorphicIntegrator(mfem::Coefficient& b_1, mfem::Coefficient& b_2, mfem::Coefficient& b_3, 
                                mfem::Coefficient& A_1, mfem::Coefficient& A_2, mfem::Coefficient& A_3,
                                mfem::Coefficient& A_4, mfem::Coefficient& A_5, mfem::Coefficient& A_8,
                                mfem::Coefficient& A_10, mfem::Coefficient& A_11, mfem::Coefficient& A_13,
                                mfem::Coefficient& A_14, mfem::Coefficient& A_15, Block block);
        
        // Assemble the micromorphic element matrix for a given BilinearForm
        void AssembleElementMatrix(const mfem::FiniteElement& el,mfem::ElementTransformation& Tr, 
                                    mfem::DenseMatrix& elmat);

        // Asssemble the micromorphic element matrix for a given MixedBilinearForm
        void AssembleElementMatrix2(const mfem::FiniteElement& trial_fe, const mfem::FiniteElement& test_fe, 
                                        mfem::ElementTransformation& Trans, mfem::DenseMatrix& elmat);

        // Computes the required data to use AddMultPA for a given BilinearForm
        void AssemblePA(const mfem::FiniteElementSpace& fes);

        // Computes the required data to use AddMultPA for a given MixedBilinearForm
        void AssemblePA(const mfem::FiniteElementSpace& trial_fes, const mfem::FiniteElementSpace& test_fes);

        // Compute the matrix-vector product of the Operator that owns this integrator and Vector x
        void AddMultPA(const mfem::Vector& x, mfem::Vector& y) const;
        
        // Assemble the diagonal for a given BilinearForm to use OperatorJacobiSmooother
        void AssembleDiagonalPA(mfem::Vector& diag);
};

#endif
