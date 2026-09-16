#ifndef AFFINE_STRESS_STRAIN
#define AFFINE_STRESS_STRAIN

#include "mfem.hpp"
#include "utilities.hpp"

// Compute the element-wise displacement gradient
void CalcDisplacementGradient(const mfem::GridFunction& u, mfem::GridFunction& grad_u);

// Calculate the element-wise Green-Lagrange strain 
void CalcGreenLagrangeStrain(const mfem::GridFunction& u, mfem::GridFunction& E);

// Compute the element-wise Von-Mises stress
void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress);

// Compute the element-wise stress for the hyper elastic model
template<StressConfiguration config>
void CalcAffineIsotropicStress(const mfem::GridFunction& u, const AffineIsotropicMaterial& material, 
                                    mfem::GridFunction& stress);

// Get the total Helmholtz free energy
double GetAffineIsotropicHelmholtzEnergy(const mfem::GridFunction& u, const AffineIsotropicMaterial& material);

// Compute the element-wise stress for the affine Fung exponential model
template<StressConfiguration config, int dim>
void CalcAffineFungStress(const mfem::GridFunction& u, const AffineFungMaterial& material, 
                            mfem::GridFunction& stress);

// Get the total Helmholtz free energy
template<int dim>
double GetAffineFungHelmholtzEnergy(const mfem::GridFunction& u, const AffineFungMaterial& material);

#endif
