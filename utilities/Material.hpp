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
    IsotropicMindlin,
    IsotropicEringen,
    FungEringen2D,
    FungEringen3D
};

class MicromorphicMaterial
{
    protected:
        
        // Material description
        MaterialDescription mat_des_;

        // Array of material properties 
        std::unordered_map<std::string, mfem::Coefficient*> params_;

    public:

        // Get a pointer to the material property coefficient by name
        mfem::Coefficient* GetMatProp(const std::string name) const {return params_.at(name);}

        // Get the description of the material
        MaterialDescription GetMaterialDescription() const {return mat_des_;}
};

class IsotropicMicromorphicMaterial : public MicromorphicMaterial
{       
    public:
        
        IsotropicMicromorphicMaterial() {}

        // Set the micromorphic material properties for Mindlin's formulation
        void SetMindlinProps(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& b1, 
                                mfem::Coefficient& b2, mfem::Coefficient& b3, mfem::Coefficient& g1,
                                mfem::Coefficient& g2, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                                mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                                mfem::Coefficient& A8, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                                mfem::Coefficient& A13, mfem::Coefficient& A14, mfem::Coefficient& A15);

        // Set the micromorphic material properties for Eringen's formulation
        void SetEringenProps(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& eta, 
                                mfem::Coefficient& nu, mfem::Coefficient& kappa, mfem::Coefficient& tau, 
                                mfem::Coefficient& sigma, mfem::Coefficient& tau1, mfem::Coefficient& tau2, 
                                mfem::Coefficient& tau3, mfem::Coefficient& tau4, mfem::Coefficient& tau5, 
                                mfem::Coefficient& tau6, mfem::Coefficient& tau7, mfem::Coefficient& tau8, 
                                mfem::Coefficient& tau9, mfem::Coefficient& tau10, mfem::Coefficient& tau11);

        void CheckPositiveDefinite(mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);

};

class FungMicromorphicMaterial : public MicromorphicMaterial
{
    public:

        FungMicromorphicMaterial() {}

        void Set2DFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6);

        void Set3DFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6, mfem::Coefficient& A7, mfem::Coefficient& A8, 
                            mfem::Coefficient& A9, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                            mfem::Coefficient& A12, mfem::Coefficient& A13, mfem::Coefficient& A14, 
                            mfem::Coefficient& A15, mfem::Coefficient& A16, mfem::Coefficient& A17, 
                            mfem::Coefficient& A18, mfem::Coefficient& A19, mfem::Coefficient& A20, 
                            mfem::Coefficient& A21);

        void SetEringenProps(mfem::Coefficient& eta, mfem::Coefficient& nu, mfem::Coefficient& kappa, 
                                mfem::Coefficient& tau, mfem::Coefficient& sigma, mfem::Coefficient& tau1, 
                                mfem::Coefficient& tau2, mfem::Coefficient& tau3, mfem::Coefficient& tau4, 
                                mfem::Coefficient& tau5, mfem::Coefficient& tau6, mfem::Coefficient& tau7, 
                                mfem::Coefficient& tau8, mfem::Coefficient& tau9, mfem::Coefficient& tau10, 
                                mfem::Coefficient& tau11);
};

#endif
