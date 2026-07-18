#ifndef AFFINE_INTEGRATORS_HPP
#define AFFINE_INTEGRATORS_HPP

#include "mfem.hpp"
#include "utilities.hpp"

class AffineFungIntegrator : public mfem::NonlinearFormIntegrator
{
    private:

        // Contains material property coefficients
        Material* material_;

        // Matrices used for element residual/gradient computation
        mfem::DenseMatrix Gradu_, F_, S_, E_, A_, dSdu_;
        mfem::DenseMatrix dNdeta_, dNdx_, dLambdadE_, tmp1_, tmp2_;

        double Lambda_; // Strain-stiffening exponent
        
        // Material properties and stiffening exponent
        double a_, A1_, A2_, A3_, A4_, A5_, A6_, A7_, A8_, A9_, A10_, A11_;
        double A12_, A13_, A14_, A15_, A16_, A17_, A18_, A19_, A20_, A21_;

        // Get the Voigt index corresponding to i and j
        template<int dim>
        int MapVoigt(const int i, const int j);

        // Compute the Green-Lagrange strain tensor
        // Result is stored in E_
        void ComputeE();

        // Compute the energy exponent Lambda
        // Result is stored in Lambda_
        template<int dim>
        void ComputeLambda();

        // Compute the derivative of the energy exponential with 
        // respect to the Green-Lagrange strain
        // Result is stored in dLambdadE_
        template<int dim>
        void ComputedLambdadE();

        // Compute the constant portion of the Voigt stiffness tensor
        // The result is stored in A_
        template<int dim>
        void ComputeA();

        template<int dim>
        void ComputeFungBLMResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::Vector& elvect);

        template<int dim>
        void ComputeFungBLMuGradient(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::DenseMatrix& elmat);

    public:

        AffineFungIntegrator(AffineFungMaterial& material) : material_(&material) {}

        void AssembleElementVector(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::Vector& elvect) override;

        void AssembleElementGrad(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::DenseMatrix& elmat) override;
};

class AffineIsotropicIntegrator : public mfem::NonlinearFormIntegrator
{
    private:

        // Houses the material property coefficients
        Material* material_;

        // Matrices used for element residual/gradient computation
        mfem::DenseMatrix Gradu_, F_, S_, dSdu_, tmp1_, dNdeta_, dNdx_;

        // Material property values
        double mu_, lambda_;

    public:

        AffineIsotropicIntegrator(AffineIsotropicMaterial& material) : material_(&material) {}

        void AssembleElementVector(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::Vector& elvect) override;

        void AssembleElementGrad(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::DenseMatrix& elmat) override;

};

class AffinePK1TractionIntegrator : public CustomNonlinearFormIntegrator
{
    private:

        // Vectors used to compute tractions
        mfem::Vector N_, T_vec_;

        // PK1 traction coefficient (not owned)
        mfem::VectorCoefficient* T_;
        bool owns_T_;

    public:
        
        AffinePK1TractionIntegrator() : T_(nullptr), owns_T_(false) {}

        void SetTractionCoefficient(mfem::VectorCoefficient* T, const bool owns_T = true) override;

        void AssembleElementVector(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::Vector& elvect) override;

        void AssembleElementGrad(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr,
                                    const mfem::Vector& elfun, mfem::DenseMatrix& elmat) override;

        ~AffinePK1TractionIntegrator();
};

#endif
