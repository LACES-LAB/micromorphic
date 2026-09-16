#ifndef MICROMORPHIC_STRESS_STRAIN_HPP
#define MICROMORPHIC_STRESS_STRAIN_HPP

#include "mfem.hpp"
#include "utilities.hpp"
#include <cmath>
#include <algorithm>

// Compute the element-wise displacement gradient
void CalcDisplacementGradient(const mfem::GridFunction& u, mfem::GridFunction& Grad_u);

// Compute the element-wise linearized Green-Lagrange strain
void CalcLinearStrain(const mfem::GridFunction& u, mfem::GridFunction& eps);

// Compute the element-wise Green-Lagrange strain
void CalcGreenLagrangeStrain(const mfem::GridFunction& u, mfem::GridFunction& E);

// Compute the element-wise Von Mises equivalent stress
void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress);

// Compute the element-wise relative strain for Mindlin or Eringen's formulation
template<LinearFormulation form>
void CalcMicromorphicLinearRelativeStrain(const mfem::GridFunction& u, 
                                            const mfem::GridFunction& phi, 
                                            mfem::GridFunction& relative_strain);

// Compute the element-wise linear double strain (same for Mindlin's and Eringen's formulations)
void CalcMicromorphicLinearDoubleStrain(const mfem::GridFunction& phi, 
                                        mfem::GridFunction& double_strain);

// Compute the element-wise symmetric stress tensor for Mindlin's / Eringen's formulation
template<LinearFormulation form>
void CalcMicromorphicLinearSymStress(const mfem::GridFunction& macro_strain, 
                                        const mfem::GridFunction& relative_strain,  
                                        const MicromorphicIsotropicMaterial& material, 
                                        mfem::GridFunction& sym_stress);

// Compute the element-wise unsymmetric stress tensor for Mindlin's / Eringen's formulation
template<LinearFormulation form>
void CalcMicromorphicLinearUnsymStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, 
                                        const MicromorphicIsotropicMaterial& material, 
                                        mfem::GridFunction& unsym_stress);

// Compute the element-wise unsymmetric stress tensor for Mindlin's / Eringen's formulation
template<LinearFormulation form>
void CalcMicromorphicLinearDoubleStress(const mfem::GridFunction& double_strain, 
                                        const MicromorphicIsotropicMaterial& material, 
                                        mfem::GridFunction& double_stress);

// Compute the element-wise relative strain for Eringen's / the physical formulation
template<NonlinearFormulation form>
void CalcMicromorphicNonlinearRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                                mfem::GridFunction& Eps);

// Compute the element-wise double strain (same for both Eringen's and the physical formulation)
void CalcMicromorphicNonlinearDoubleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            mfem::GridFunction& Gamma);


// Compute the element-wise unsymmetric stress for Eringen's / the physical isotropic formulation
template<NonlinearFormulation form, StressConfiguration config>
void CalcMicromorphicIsotropicUnsymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            const MicromorphicIsotropicMaterial& material, 
                                            mfem::GridFunction& unsym_stress);

// Compute the element-wise symmetric PK2 stress for Eringen's / the physical isotropic formulation
template<NonlinearFormulation form, StressConfiguration config>
void CalcMicromorphicIsotropicSymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const MicromorphicIsotropicMaterial& material, 
                                        mfem::GridFunction& sym_stress);

// Compute the element-wise double stress (same for Eringen's / the physical isotropic and Fung formulations)
template<StressConfiguration config>
void CalcMicromorphicIsotropicDoubleStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                            const MicromorphicIsotropicMaterial& material,
                                            mfem::GridFunction& m);

// Get the total Helmholtz free energy for Eringen's / the physical isotropic formulation
template<NonlinearFormulation form>
double GetMicromorphicIsotropicHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                const MicromorphicIsotropicMaterial &material);

// Compute the element-wise unsymmetric PK2 stress for the exponentially stiffening Fung-Eringen formulation
template<NonlinearFormulation form, StressConfiguration config, int dim>
void CalcMicromorphicFungUnsymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const MicromorphicFungMaterial& material, mfem::GridFunction& unsym_stress);

// Compute the element-wise symmetric PK2 stress for the exponentially stiffening Fung-Eringen formulation
template<NonlinearFormulation form, StressConfiguration config, int dim>
void CalcMicromorphicFungSymStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const MicromorphicFungMaterial& material, mfem::GridFunction& sym_stress);

// Get the total Helmholtz free energy for the Fung Eringen or Physical FD formulation
template<NonlinearFormulation form, int dim>
double GetMicromorphicFungHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                            const MicromorphicFungMaterial& material);

// Get the Forbenius norm of a Lagrange interpolated tensor quantity
// "forb_norm" must be defined on the same mesh and order fespace as "tensor"
void CalcForbeniusNorm(const mfem::GridFunction& tensor, mfem::GridFunction& forb_norm);

#endif
