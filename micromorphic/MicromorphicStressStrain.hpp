#ifndef MICROMORPHIC_STRESS_STRAIN_HPP
#define MICROMORPHIC_STRESS_STRAIN_HPP

#include "mfem.hpp"
#include "MicromorphicMaterial.hpp"
#include <cmath>
#include <algorithm>

// Compute the element-wise displacment gradient grad
void CalcDispGrad(const mfem::GridFunction& u, mfem::GridFunction& disp_grad);

// Compute the element-wise strain
void CalcStrain(const mfem::GridFunction& u, mfem::GridFunction& eps);

// Compute the element-wise 
void CalcGreenLagrangeStrain(const mfem::GridFunction& u, mfem::GridFunction& E);

// Compute the element-wise Cauchy Stress (assumes isotropy)
void CalcCauchyStress(const mfem::GridFunction& eps, mfem::Coefficient& mu,
                        mfem::Coefficient& lambda, mfem::GridFunction& sigma);

// Compute the element-wise Von-Mises stress
void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress);

// Compute the element-wise couple strain for Mindlin's linear formulation
void CalcMindlinCoupleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                mfem::GridFunction& e);

// Compute the element-wise micro strain for Mindlin's linear formulation
void CalcMindlinMicroStrain(const mfem::GridFunction& phi, mfem::GridFunction& K);

// Compute the element-wise Cauchy stress for Mindlin's linear formulation
void CalcMindlinCauchyStress(const mfem::GridFunction& eps, const mfem::GridFunction& e,  
                                IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma);

// Compute the element-wise couple stress for Mindlin's linear formulation
void CalcMindlinCoupleStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, 
                                IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& s);
    
// Compute the element-wise micro stress for Mindlin's linear formulation
void CalcMindlinMicroStress(const mfem::GridFunction& K, IsotropicMicromorphicMaterial& MicroMat, 
                                mfem::GridFunction& S);

// Compute the element-wise couple strain for Eringen's linear formulation
void CalcEringenCoupleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                mfem::GridFunction& psi);

// Compute the element-wise micro strain for Eringen's linear formulation
void CalcEringenMicroStrain(const mfem::GridFunction& phi, mfem::GridFunction& gamma);

// Compute the element-wise unsymmetric Cauchy stress for Eringen's linear formulation
void CalcEringenUnsymCauchyStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                    IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& sigma);

// Compute the element-wise symmetric couple stress for Eringen's linear formulation
void CalcEringenSymCoupleStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                    IsotropicMicromorphicMaterial& MicroMat, mfem::GridFunction& s);

// Compute the element-wise micro stress for Eringen's linear formulation
void CalcEringenMicroStress(const mfem::GridFunction& gamma, IsotropicMicromorphicMaterial& MicroMat, 
                            mfem::GridFunction& m);

// Compute the element-wise couple strain for Eringen's finite deformation formulation
void CalcEringenFDCoupleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                mfem::GridFunction& Eps);

// Compute the element-wise micro strain for Eringen's finite deformation formulation
void CalcEringenFDMicroStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                mfem::GridFunction& Gamma);

// Compute the element-wise unsymmetric Cauchy stress for Eringen's finite deformation formulation
void CalcEringenFDUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                    const mfem::GridFunction& Eps, IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& sigma);

// Compute the element-wise symmetric couple stress for Eringen's finite deformation formulation
void CalcEringenFDSymCoupleStress(const mfem::GridFunction& u, const mfem::GridFunction& E, 
                                    const mfem::GridFunction& Eps, IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& s);

// Compute the element-wise micro stress for Eringen's finite deformation formulation
void CalcEringenFDMicroStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                const mfem::GridFunction& Gamma, IsotropicMicromorphicMaterial& MicroMat,
                                mfem::GridFunction& m);

#endif
