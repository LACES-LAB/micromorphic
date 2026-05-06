#ifndef MICROMORPHICINTEGRATOR_HPP
#define MICROMORPHICINTEGRATOR_HPP

#include "mfem.hpp"
#include "MicromorphicPartialAssemblyKernels.hpp"
#include "MicromorphicMaterial.hpp"
#include <algorithm>
#include <memory>
#include <cmath>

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
        IsotropicMicromorphicMaterial* material_;

        // Material description (formulation)
        MaterialDescription mat_des_;
        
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

        // Material property values
        double lambda_, mu_;
        double b1_, b2_, b3_, g1_, g2_; // Mindlin only
        double A1_, A2_, A3_, A4_, A5_, A8_; // Mindlin only
        double A10_, A11_, A13_, A14_, A15_; // Mindlin only
        double eta_, nu_, kappa_, tau_, sigma_; // Eringen only
        double tau1_, tau2_, tau3_, tau4_, tau5_, tau6_; // Eringen only
        double tau7_, tau8_, tau9_, tau10_, tau11_; // Eringen only

        void AssembleMindlinTopLeftElementMatrix(const mfem::FiniteElement& el, 
                                                    mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat);

        void AssembleEringenTopLeftElementMatrix(const mfem::FiniteElement& el, 
                                                    mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat);

        void AssembleMindlinBottomRightElementMatrix(const mfem::FiniteElement& el, 
                                                        mfem::ElementTransformation& Tr, 
                                                        mfem::DenseMatrix& elmat);
        
        void AssembleEringenBottomRightElementMatrix(const mfem::FiniteElement& el, 
                                                        mfem::ElementTransformation& Tr, 
                                                        mfem::DenseMatrix& elmat);
        
        void AssembleMindlinTopRightElementMatrix(const mfem::FiniteElement& trial_fe, 
                                                    const mfem::FiniteElement& test_fe, 
                                                    mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat);

        void AssembleEringenTopRightElementMatrix(const mfem::FiniteElement& trial_fe, 
                                                    const mfem::FiniteElement& test_fe, 
                                                    mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat);
        
        void AssembleMindlinBottomLeftElementMatrix(const mfem::FiniteElement& trial_fe, 
                                                    const mfem::FiniteElement& test_fe, 
                                                    mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat);
        
        void AssembleEringenBottomLeftElementMatrix(const mfem::FiniteElement& trial_fe, 
                                                    const mfem::FiniteElement& test_fe, 
                                                    mfem::ElementTransformation& Tr, 
                                                    mfem::DenseMatrix& elmat);

    public:

        MicromorphicIntegrator(IsotropicMicromorphicMaterial& material, Block block);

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

class IsotropicFDMicromorphicIntegrator : public mfem::BlockNonlinearFormIntegrator
{
    protected:
        
        // Houses the micromorphic material properties (Eringen's formulation only)
        MicromorphicMaterial* material_;

        // Matrices, vectors, and tensors used to compute the element matrices
        mfem::DenseMatrix Gradu_, phi_, F_, chi_, S_, dSdu_, dSdphi_, dMdu_, dMdphi_;
        mfem::DenseMatrix dNdeta_u_, dNdx_u_, dNdeta_phi_, dNdx_phi_;
        mfem::DenseMatrix tmp1_, tmp2_, tmp3_, tmp4_, tmp5_, tmp6_;
        mfem::Vector N_phi_;
        mfem::DenseTensor Gradphi_, M_, tmp7_, tmp8_;

        // Material property values
        double lambda_, mu_, eta_, nu_, kappa_, tau_, sigma_;
        double tau1_, tau2_, tau3_, tau4_, tau5_, tau6_;
        double tau7_, tau8_, tau9_, tau10_, tau11_;

        void ComputeFDBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    mfem::Vector& elresvec);

        void ComputeFDBAMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun, 
                                    mfem::Vector& elresvec);
        
        void ComputeFDBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::DenseMatrix& elgradmat);

        void ComputeFDBLMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::DenseMatrix& elgradmat);

        void ComputeFDBAMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    mfem::DenseMatrix& elgradmat);

        void ComputeFDBAMphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::DenseMatrix& elgradmat);
    
    public:

        // Requires an IsotropicMicromorphicMaterial with Eringen material parameters
        IsotropicFDMicromorphicIntegrator(MicromorphicMaterial& material) : material_(&material) {}

        // Assemble the total lagrangian element residual vectors
        void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec) override;

        // Assemble the total lagrangian element gradient matrices
        void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

class FungFDMicromorphicIntegrator : public IsotropicFDMicromorphicIntegrator
{
    private:

        mfem::DenseMatrix E_, A_, dLambdadE_;
        
        double Lambda_; // Energy exponent
        
        // Material parameters
        double a_, A1_, A2_, A3_, A4_, A5_, A6_, A7_, A8_, A9_, A10_, A11_;
        double A12_, A13_, A14_, A15_, A16_, A17_, A18_, A19_, A20_, A21_;

        // Map the indicies i and j to Voigt indices to index the material tensor A_
        template<int dim>
        int MapVoigt(const int i, const int j);

        // Computes the Green-Langrange strain
        // Uses current values stored in Gradu_
        // The result is stored in E_ (does not set the size)
        void ComputeE();

        // Gets the energy exponent Lambda = E_kl A_klmn E_mn
        // Uses the current values in E_ in computation
        // Result is stored in Lambda_
        template<int dim>
        void ComputeLambda();

        // Computes d Lambda / d E_kl
        // Uses the current values in E_ in computation
        // Result is stored in dLambdadE_ (does not set the size)
        template<int dim>
        void ComputedLambdadE();

        // Computes A_klmn in Voigt notation
        // Uses current values in A1_-A21_ in computation
        // Result is stored in A_ (does not set the size)
        template<int dim>
        void ComputeA();

        template<int dim>
        void ComputeFungFDBLMResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                        mfem::ElementTransformation& Tr, 
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::Vector& elresvec);

        template<int dim>
        void ComputeFungFDBLMuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                        mfem::ElementTransformation& Tr,
                                        const mfem::Array<const mfem::Vector*>& elfun,
                                        mfem::DenseMatrix& elgradmat);

    public:

        FungFDMicromorphicIntegrator(MicromorphicMaterial& material) : IsotropicFDMicromorphicIntegrator(material) {}
        
        // Assemble the total lagrangian element residual vectors
        void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec) override;

        // Assemble the total lagrangian element gradient matrices
        void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

class FDMicromorphicTractionIntegrator : public mfem::BlockNonlinearFormIntegrator
{
    protected: 
        
        // Matrices, vectors, and tensors used to compute the element matrices
        mfem::DenseMatrix Gradu_, phi_, F_, chi_, dNdeta_u_, dNdx_u_;
        mfem::Vector N_u_, N_phi_, T_vec_, DT_vec_, tmp1_, tmp2_;

        // Traction Coefficients
        mfem::VectorCoefficient* T_; // Cauchy-type tractions
        mfem::VectorCoefficient* DT_; // Double tractions
        bool owns_T_, owns_DT_; // Ownership flags

    public:

        FDMicromorphicTractionIntegrator();

        // Set the Cauchy (space = 0) or double (space = 1) traction vector coefficient
        void SetTractionCoefficient(mfem::VectorCoefficient* T, const int space, 
                                    const bool owns_T = true);

        void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec) override
        {MFEM_ABORT("Cannot assemble element vector for base class FDMicromorphicTractionIntegrator.");}
 
        void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                mfem::ElementTransformation& Tr,
                                const mfem::Array<const mfem::Vector*>& elfun,
                                const mfem::Array2D<mfem::DenseMatrix*>& elmats) override
        {MFEM_ABORT("Cannot assemble element gradient matrix for base class FDMicromorphicTractionIntegrator.");}

        ~FDMicromorphicTractionIntegrator();
};

class FDMicromorphicPK2TractionIntegrator : public FDMicromorphicTractionIntegrator
{
    private:

        void ComputeForceTractionResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            const mfem::Vector& u_fun, mfem::Vector& el_trac_vec);

        void ComputeDoubleTractionResidual(const mfem::Array<const mfem::FiniteElement*>& el, 
                                            mfem::ElementTransformation& Tr, 
                                            const mfem::Array<const mfem::Vector*>& elfun, 
                                            mfem::Vector& el_dub_trac_vec);
        
        void ComputeForceTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr, 
                                                mfem::DenseMatrix& elgradmat);

        void ComputeForceTractionuGradient(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::DenseMatrix& elgradmat);

        void ComputeDoubleTractionuGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                            mfem::ElementTransformation& Tr,
                                            const mfem::Array<const mfem::Vector*>& elfun,
                                            mfem::DenseMatrix& elgradmat);
        
        void ComputeDoubleTractionphiGradient(const mfem::Array<const mfem::FiniteElement*>& el,
                                                mfem::ElementTransformation& Tr,
                                                const mfem::Array<const mfem::Vector*>& elfun,
                                                mfem::DenseMatrix& elgradmat);
    
    public:

        FDMicromorphicPK2TractionIntegrator() {}
        
        // Assemble the total lagrangian PK2 traction residuals
        void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec) override;

        // Assemble the total lagrangian PK2 traction gradients 
        void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

class FDMicromorphicPK1TractionIntegrator : public FDMicromorphicTractionIntegrator
{
    private: 

        void ComputeForceTractionResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::Vector& el_trac_vec);

        void ComputeDoubleTractionResidual(const mfem::FiniteElement& el, mfem::ElementTransformation& Tr, 
                                            mfem::Vector& el_dub_trac_vec);

    public:

        FDMicromorphicPK1TractionIntegrator() {}
        
        // Assemble the total lagrangian PK1 traction residuals
        void AssembleElementVector(const mfem::Array<const mfem::FiniteElement*>& el, 
                                    mfem::ElementTransformation& Tr, 
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array<mfem::Vector*>& elvec) override;

        // Assemble the total lagrangian PK1 traction gradients (returns zero matrices)
        void AssembleElementGrad(const mfem::Array<const mfem::FiniteElement*>& el,
                                    mfem::ElementTransformation& Tr,
                                    const mfem::Array<const mfem::Vector*>& elfun,
                                    const mfem::Array2D<mfem::DenseMatrix*>& elmats) override;
};

#endif
