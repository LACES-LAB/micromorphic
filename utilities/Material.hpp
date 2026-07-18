#ifndef MATERIAL_HPP
#define MATERIAL_HPP

#include "mfem.hpp"
#include <cmath>
#include <iostream>
#include <array>
#include <numeric>

// Material is a wrapper for material properties

enum MaterialDescription
{
    AffineIsotropic,
    AffineFung,
    MicromorphicIsotropic,
    MicromorphicFung
};

enum IsotropicFormulation
{
    Mindlin,
    Eringen
};

class Material
{
    protected:
        
        // Material description
        MaterialDescription mat_des_;

        // Array of material properties 
        std::unordered_map<std::string, mfem::Coefficient*> params_;

        // If true the Material Destructor will delete the array of coefficient pointers
        bool owns_coeffs_;

        // Coefficients used if double constructors are called
        std::vector<std::unique_ptr<mfem::ConstantCoefficient>> coeffs_;

    public:

        // Get a pointer to the material property coefficient by name
        mfem::Coefficient* GetMatProp(const std::string name) const {return params_.at(name);}

        // Get the description of the material
        MaterialDescription GetMaterialDescription() const {return mat_des_;}
};

class AffineIsotropicMaterial : public Material
{
    public:

        AffineIsotropicMaterial(double lambda, double mu);

        AffineIsotropicMaterial(mfem::Coefficient& lambda, mfem::Coefficient& mu);
};

class AffineFungMaterial : public Material
{
    public:

        AffineFungMaterial(double a, double A1, double A2, double A3, double A4, double A5, double A6);
        
        AffineFungMaterial(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6);

        AffineFungMaterial(double a, double A1, double A2, double A3, double A4, double A5, double A6, 
                            double A7, double A8, double A9, double A10, double A11, double A12, 
                            double A13, double A14, double A15, double A16, double A17, double A18, 
                            double A19, double A20, double A21);
                
        AffineFungMaterial(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6, mfem::Coefficient& A7, mfem::Coefficient& A8, 
                            mfem::Coefficient& A9, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                            mfem::Coefficient& A12, mfem::Coefficient& A13, mfem::Coefficient& A14, 
                            mfem::Coefficient& A15, mfem::Coefficient& A16, mfem::Coefficient& A17, 
                            mfem::Coefficient& A18, mfem::Coefficient& A19, mfem::Coefficient& A20, 
                            mfem::Coefficient& A21);
};

class MicromorphicIsotropicMaterial : public Material
{       
    private:

        IsotropicFormulation formulation_;

    public:
        
        MicromorphicIsotropicMaterial() {}

        void SetMindlinProps(double lambda, double mu, double b1, double b2, double b3, double g1,
                                double g2, double A1, double A2, double A3, double A4, double A5, 
                                double A8, double A10, double A11, double A13, double A14, double A15);

        void SetMindlinProps(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& b1, 
                                mfem::Coefficient& b2, mfem::Coefficient& b3, mfem::Coefficient& g1,
                                mfem::Coefficient& g2, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                                mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                                mfem::Coefficient& A8, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                                mfem::Coefficient& A13, mfem::Coefficient& A14, mfem::Coefficient& A15);

        void SetEringenProps(double lambda, double mu, double eta, double nu, double kappa, double tau, 
                                double sigma, double tau1, double tau2, double tau3, double tau4, double tau5, 
                                double tau6, double tau7, double tau8, double tau9, double tau10, double tau11);
        
        void SetEringenProps(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& eta, 
                                mfem::Coefficient& nu, mfem::Coefficient& kappa, mfem::Coefficient& tau, 
                                mfem::Coefficient& sigma, mfem::Coefficient& tau1, mfem::Coefficient& tau2, 
                                mfem::Coefficient& tau3, mfem::Coefficient& tau4, mfem::Coefficient& tau5, 
                                mfem::Coefficient& tau6, mfem::Coefficient& tau7, mfem::Coefficient& tau8, 
                                mfem::Coefficient& tau9, mfem::Coefficient& tau10, mfem::Coefficient& tau11);

        void CheckPositiveDefinite(mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);

        IsotropicFormulation GetFormulation() {return formulation_;}
};

class MicromorphicFungMaterial : public Material
{
    public:

        MicromorphicFungMaterial() {}

        void SetFungProps(double a, double A1, double A2, double A3, double A4, double A5, double A6);

        void SetFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6);

        void SetFungProps(double a, double A1, double A2, double A3, double A4, double A5, double A6, 
                            double A7, double A8, double A9, double A10, double A11, double A12, 
                            double A13, double A14, double A15, double A16, double A17, double A18, 
                            double A19, double A20, double A21);

        void SetFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6, mfem::Coefficient& A7, mfem::Coefficient& A8, 
                            mfem::Coefficient& A9, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                            mfem::Coefficient& A12, mfem::Coefficient& A13, mfem::Coefficient& A14, 
                            mfem::Coefficient& A15, mfem::Coefficient& A16, mfem::Coefficient& A17, 
                            mfem::Coefficient& A18, mfem::Coefficient& A19, mfem::Coefficient& A20, 
                            mfem::Coefficient& A21);

        void SetEringenProps(double eta, double nu, double kappa, double tau, double sigma, double tau1, 
                                double tau2, double tau3, double tau4, double tau5, double tau6, 
                                double tau7, double tau8, double tau9, double tau10, double tau11);

        void SetEringenProps(mfem::Coefficient& eta, mfem::Coefficient& nu, mfem::Coefficient& kappa, 
                                mfem::Coefficient& tau, mfem::Coefficient& sigma, mfem::Coefficient& tau1, 
                                mfem::Coefficient& tau2, mfem::Coefficient& tau3, mfem::Coefficient& tau4, 
                                mfem::Coefficient& tau5, mfem::Coefficient& tau6, mfem::Coefficient& tau7, 
                                mfem::Coefficient& tau8, mfem::Coefficient& tau9, mfem::Coefficient& tau10, 
                                mfem::Coefficient& tau11);
};

#endif
