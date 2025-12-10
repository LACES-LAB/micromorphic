#ifndef MICROMORPHICINTEGRATOR_HPP
#define MICROMORPHICINTEGRATOR_HPP

#include "mfem.hpp"
#include "MicromorphicPartialAssemblyKernels.hpp"
#include "MicromorphicMaterial.hpp"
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

        // Houses the micromorphic material properties 
        MicromorphicMaterial* material_;

        // Formulation used
        Formulation form_;
        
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
        std::unique_ptr<mfem::QuadratureFunction> qvec_D_, qvec_N_; // D = derivatives, N = values

        // Material properties for partial assembly (Mindlin's formulation)
        std::unique_ptr<mfem::CoefficientVector> Lambda_cvec_, Mu_cvec_; 
        std::unique_ptr<mfem::CoefficientVector> b1_cvec_, b2_cvec_, b3_cvec_;
        std::unique_ptr<mfem::CoefficientVector> g1_cvec_, g2_cvec_;
        std::unique_ptr<mfem::CoefficientVector> A1_cvec_, A2_cvec_, A3_cvec_, A4_cvec_;
        std::unique_ptr<mfem::CoefficientVector> A5_cvec_, A8_cvec_, A10_cvec_, A11_cvec_;
        std::unique_ptr<mfem::CoefficientVector> A13_cvec_, A14_cvec_, A15_cvec_;

    public:

        MicromorphicIntegrator(MicromorphicMaterial& material, Block block);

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

class FiniteDeformationMicromorphicIntegrator : public mfem::BlockNonlinearFormIntegrator
{
    private:
        
        // Houses the micromorphic material properties (Eringen only)
        MicromorphicMaterial* material_;

        // Displacement field that the geometry is updated to
        //mfem::Vector u_geo_;
        //bool update_geo_ = false;
        
    public:

        FiniteDeformationMicromorphicIntegrator(MicromorphicMaterial& material);

        // Update the geometry displacements for hybrid total/updated lagrangian scheme
        //void UpdateGeometryDisplacements(const mfem::Vector& u_geo);

        // Assemble the element residual vectors for both u and phi vector blocks
        void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec) override;

        // Assemble the element gradient matrices for all 4 matrix blocks
        void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

#endif
