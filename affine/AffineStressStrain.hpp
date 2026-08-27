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

// Compute the element-wise PK2 stress for the hyper elastic model
void CalcAffineIsotropicPK2Stress(const mfem::GridFunction& u, const AffineIsotropicMaterial& material, 
                                    mfem::GridFunction& S);

// Compute the element-wise PK2 stress for the hyper elastic model
void CalcAffineIsotropicPK1Stress(const mfem::GridFunction& u, const AffineIsotropicMaterial& material,
                                    mfem::GridFunction& P);         

// Compute the element-wise Cauchy stress for the hyper elastic model
void CalcAffineIsotropicCauchyStress(const mfem::GridFunction& u, const AffineIsotropicMaterial& material,
                                        mfem::GridFunction& sigma);

// Get the total Helmholtz free energy
double GetAffineIsotropicHelmholtzEnergy(const mfem::GridFunction& u, const AffineIsotropicMaterial& material);

// Compute the element-wise PK2 stress for the AffineFung exponential model
template<int dim>
void CalcAffineFungPK2Stress(const mfem::GridFunction& u, const AffineFungMaterial& material, 
                                mfem::GridFunction& S);

// Compute the element-wise PK1 stress for the AffineFung exponential model
template<int dim>
void CalcAffineFungPK1Stress(const mfem::GridFunction& u, const AffineFungMaterial& material, 
                                mfem::GridFunction& P);

// Compute the element-wise Cauchy stress for the AffineFung exponential model
template<int dim>
void CalcAffineFungCauchyStress(const mfem::GridFunction& u, const AffineFungMaterial& material, 
                                mfem::GridFunction& sigma);

// Get the total Helmholtz free energy
template<int dim>
double GetAffineFungHelmholtzEnergy(const mfem::GridFunction& u, const AffineFungMaterial& material);

#endif
