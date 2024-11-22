#ifndef MICROMORPHIC_STRESS_STRAIN_HPP
#define MICROMORPHIC_STRESS_STRAIN_HPP

#include "mfem.hpp"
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
void CalcCauchyStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, mfem::Coefficient& Lambda, 
                        mfem::Coefficient& Mu, mfem::Coefficient& g_1, mfem::Coefficient& g_2, 
                        mfem::GridFunction& sigma);

// Compute the Cauchy Stress for the elastic case
void CalcCauchyStress(const mfem::GridFunction& eps, mfem::Coefficient& Mu,
                            mfem::Coefficient& Lambda, mfem::GridFunction& sigma);

// Compute the elemental couple stress s from the elemental strain eps and the 
// elemental couple strain e.
void CalcCoupleStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, mfem::Coefficient& b_1, 
                        mfem::Coefficient& b_2, mfem::Coefficient& b_3, mfem::Coefficient& g_1, 
                        mfem::Coefficient& g_2, mfem::GridFunction& s);

// Compute the elemental microstress S from the elemental microstrain K.
void CalcMicroStress(const mfem::GridFunction& K, mfem::Coefficient& A_1, mfem::Coefficient& A_2, 
                        mfem::Coefficient& A_3, mfem::Coefficient& A_4, mfem::Coefficient& A_5, 
                        mfem::Coefficient& A_8, mfem::Coefficient& A_10, mfem::Coefficient& A_11, 
                        mfem::Coefficient& A_13, mfem::Coefficient& A_14, mfem::Coefficient& A_15, 
                        mfem::GridFunction& S);

// Compute the elemental Von-Mises stress from the Cauchy stress sigma
void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VonMisesStress);

#endif
