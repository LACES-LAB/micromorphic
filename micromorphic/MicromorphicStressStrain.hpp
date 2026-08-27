#ifndef MICROMORPHIC_STRESS_STRAIN_HPP
#define MICROMORPHIC_STRESS_STRAIN_HPP

#include "mfem.hpp"
#include "utilities.hpp"
#include <cmath>
#include <algorithm>

// Compute the element-wise displacement gradient
void CalcDisplacementGradient(const mfem::GridFunction& u, mfem::GridFunction& grad_u);

// Compute the element-wise linearized strain
void CalcStrain(const mfem::GridFunction& u, mfem::GridFunction& eps);

// Compute the element-wise Green-Lagrange strain
void CalcGreenLagrangeStrain(const mfem::GridFunction& u, mfem::GridFunction& E);

// Compute the element-wise Von Mises equivalent stress
void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress);

// Compute the element-wise relative strain for Mindlin's linear formulation
void CalcMindlinRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                mfem::GridFunction& e);

// Compute the element-wise double strain for Mindlin's linear formulation
void CalcMindlinDoubleStrain(const mfem::GridFunction& phi, mfem::GridFunction& K);

// Compute the element-wise Cauchy stress for Mindlin's linear formulation
void CalcMindlinCauchyStress(const mfem::GridFunction& eps, const mfem::GridFunction& e,  
                                const MicromorphicIsotropicMaterial& material, 
                                mfem::GridFunction& sigma);

// Compute the element-wise unsymmetric relative stress for Mindlin's linear formulation
void CalcMindlinRelativeStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, 
                                const MicromorphicIsotropicMaterial& material, 
                                mfem::GridFunction& s);
    
// Compute the element-wise double stress for Mindlin's linear formulation
void CalcMindlinDoubleStress(const mfem::GridFunction& K, 
                                const MicromorphicIsotropicMaterial& material, 
                                mfem::GridFunction& S);

// Compute the element-wise relative strain for Eringen's linear formulation
void CalcEringenRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                mfem::GridFunction& psi);

// Compute the element-wise double strain for Eringen's linear formulation
void CalcEringenDoubleStrain(const mfem::GridFunction& phi, mfem::GridFunction& gamma);

// Compute the element-wise unsymmetric Cauchy stress for Eringen's linear formulation
void CalcEringenUnsymCauchyStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                    const MicromorphicIsotropicMaterial& material, 
                                    mfem::GridFunction& sigma);

// Compute the element-wise symmetric Cauchy stress for Eringen's linear formulation
void CalcEringenSymCauchyStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                const MicromorphicIsotropicMaterial& material, 
                                mfem::GridFunction& s);

// Compute the element-wise double stress for Eringen's linear formulation
void CalcEringenDoubleStress(const mfem::GridFunction& gamma, 
                                const MicromorphicIsotropicMaterial& material, 
                                mfem::GridFunction& m);

// Compute the element-wise relative strain for Eringen's finite deformation formulation
void CalcMicromorphicRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    mfem::GridFunction& Eps);

// Compute the element-wise double strain for Eringen's finite deformation formulation
void CalcMicromorphicDoubleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                mfem::GridFunction& Gamma);

// GENERAL NOTE: Here "unsymmetric" in the below finite-deformation functions refers to the symmetry of 
// the computed micromorphic stress measure before any push-forward operation(s)

// Compute the element-wise unsymmetric PK2 stress for Eringen's isotropic finite deformation formulation
void CalcMicromorphicIsotropicUnsymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& S);

// Compute the element-wise symmetric PK2 stress for Eringen's isotropic finite deformation formulation
void CalcMicromorphicIsotropicSymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            const MicromorphicIsotropicMaterial& material, 
                                            mfem::GridFunction& Sigma);

// Compute the element-wise unsymmetric PK1 stress for Eringen's isotropic finite deformation formulation
void CalcMicromorphicIsotropicUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& P);

// Compute the element-wise symmetric PK1 stress for Eringen's isotropic finite deformation formulation
void CalcMicromorphicIsotropicSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                            const MicromorphicIsotropicMaterial& material, 
                                            mfem::GridFunction& Pi);

// Compute the element-wise unsymmetric Cauchy stress for Eringen's isotropic finite deformation formulation
void CalcMicromorphicIsotropicUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& sigma);

// Compute the element-wise symmetric Cauchy stress for Eringen's isotropic finite deformation formulation
void CalcMicromorphicIsotropicSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                const MicromorphicIsotropicMaterial& material, 
                                                mfem::GridFunction& s);

// Compute the element-wise double stress for Eringen's isotropic finite deformation formulation
void CalcMicromorphicIsotropicDoubleStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            const MicromorphicIsotropicMaterial& material,
                                            mfem::GridFunction& m);

// Get the total Helmholtz free energy for the isotropic finite deformation formulation
double GetMicromorphicIsotropicHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                const MicromorphicIsotropicMaterial &material);

// Compute the element-wise unsymmetric PK2 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcMicromorphicFungUnsymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const MicromorphicFungMaterial& material, 
                                        mfem::GridFunction& S_unsym);

// Compute the element-wise symmetric PK2 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcMicromorphicFungSymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const MicromorphicFungMaterial& material, 
                                        mfem::GridFunction& S_sym);

// Compute the element-wise unsymmetric PK1 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcMicromorphicFungUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const MicromorphicFungMaterial& material, 
                                        mfem::GridFunction& P_unsym);

// Compute the element-wise symmetric PK1 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcMicromorphicFungSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const MicromorphicFungMaterial& material, 
                                        mfem::GridFunction& P_sym);

// Compute the element-wise unsymmetric Cauchy stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcMicromorphicFungUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const MicromorphicFungMaterial& material, 
                                        mfem::GridFunction& sigma);

// Compute the element-wise symmetric Cauchy stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcMicromorphicFungSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const MicromorphicFungMaterial& material, 
                                        mfem::GridFunction& s);

// Get the total Helmholtz free energy for the Fung micromorphic FD formulation
template<int dim>
double GetMicromorphicFungHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                            const MicromorphicFungMaterial& material);

// Get the Forbenius norm of a Lagrange interpolated tensor quantity
// "forb_norm" must be defined on the same mesh and order fespace as "tensor"
void CalcForbeniusNorm(const mfem::GridFunction& tensor, mfem::GridFunction& forb_norm);

#endif
