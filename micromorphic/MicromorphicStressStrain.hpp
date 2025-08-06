#ifndef MICROMORPHIC_STRESS_STRAIN_HPP
#define MICROMORPHIC_STRESS_STRAIN_HPP

#include "mfem.hpp"
#include "MicromorphicMaterial.hpp"
#include <cmath>

// Compute the elemental strain eps from the displacement field u.
void CalcStrain(const mfem::GridFunction& u, mfem::GridFunction& eps);

// Compute the elemental couple strain e from the displacement field u and micro 
// displacement gradient field phi.
void CalcCoupleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                        mfem::GridFunction& e);

// Compute the elemental micro strain K from the micro displacement gradient field K.
void CalcMicroStrain(const mfem::GridFunction& phi, mfem::GridFunction& K);

// Compute the elemental Cauchy stress sigma from the elemental strain eps and 
// the elemental couple strain e.
void CalcCauchyStress(const mfem::GridFunction& eps, const mfem::GridFunction& e,  
                        MicromorphicMaterial& MicroMat, mfem::GridFunction& sigma);

// Compute the Cauchy Stress for the elastic case
void CalcCauchyStress(const mfem::GridFunction& eps, mfem::Coefficient& mu,
                            mfem::Coefficient& lambda, mfem::GridFunction& sigma);

// Compute the elemental couple stress s from the elemental strain eps and the 
// elemental couple strain e.
void CalcCoupleStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, 
                        MicromorphicMaterial& MicroMat, mfem::GridFunction& s);
    
// Compute the elemental microstress S from the elemental microstrain K.
void CalcMicroStress(const mfem::GridFunction& K, MicromorphicMaterial& MicroMat, 
                        mfem::GridFunction& S);

// Compute the elemental Von-Mises stress from the Cauchy stress sigma
void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VonMisesStress);

#endif
