#ifndef MICROMORPHIC_STRESS_STRAIN_HPP
#define MICROMORPHIC_STRESS_STRAIN_HPP

#include "mfem.hpp"
#include "MicromorphicMaterial.hpp"
#include <cmath>
#include <algorithm>

// Compute the element-wise displacment gradient grad
void CalcDispGrad(const mfem::GridFunction& u, mfem::GridFunction& disp_grad);

// Compute the element-wise linearized strain
void CalcStrain(const mfem::GridFunction& u, mfem::GridFunction& eps);

// Compute the element-wise Green-Lagrange strain
void CalcGreenLagrangeStrain(const mfem::GridFunction& u, mfem::GridFunction& E);

// Compute the element-wise isotropic Cauchy Stress
void CalcCauchyStress(const mfem::GridFunction& eps, mfem::Coefficient& mu,
                        mfem::Coefficient& lambda, mfem::GridFunction& sigma);

// Compute the element-wise Von-Mises equivalent stress
void CalcVonMisesStress(mfem::GridFunction& sigma, mfem::GridFunction& VMStress);

// Compute the element-wise relative strain for Mindlin's linear formulation
void CalcMindlinRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                mfem::GridFunction& e);

// Compute the element-wise double strain for Mindlin's linear formulation
void CalcMindlinDoubleStrain(const mfem::GridFunction& phi, mfem::GridFunction& K);

// Compute the element-wise Cauchy stress for Mindlin's linear formulation
void CalcMindlinCauchyStress(const mfem::GridFunction& eps, const mfem::GridFunction& e,  
                                const IsotropicMicromorphicMaterial& MicroMat, 
                                mfem::GridFunction& sigma);

// Compute the element-wise unsymmetric relative stress for Mindlin's linear formulation
void CalcMindlinRelativeStress(const mfem::GridFunction& eps, const mfem::GridFunction& e, 
                                const IsotropicMicromorphicMaterial& MicroMat, 
                                mfem::GridFunction& s);
    
// Compute the element-wise double stress for Mindlin's linear formulation
void CalcMindlinDoubleStress(const mfem::GridFunction& K, 
                                const IsotropicMicromorphicMaterial& MicroMat, 
                                mfem::GridFunction& S);

// Compute the element-wise relative strain for Eringen's linear formulation
void CalcEringenRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                mfem::GridFunction& psi);

// Compute the element-wise double strain for Eringen's linear formulation
void CalcEringenDoubleStrain(const mfem::GridFunction& phi, mfem::GridFunction& gamma);

// Compute the element-wise unsymmetric Cauchy stress for Eringen's linear formulation
void CalcEringenUnsymCauchyStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                    const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& sigma);

// Compute the element-wise symmetric Cauchy stress for Eringen's linear formulation
void CalcEringenSymCauchyStress(const mfem::GridFunction& e, const mfem::GridFunction& eps,  
                                const IsotropicMicromorphicMaterial& MicroMat, 
                                mfem::GridFunction& s);

// Compute the element-wise double stress for Eringen's linear formulation
void CalcEringenDoubleStress(const mfem::GridFunction& gamma, 
                                const IsotropicMicromorphicMaterial& MicroMat, 
                                mfem::GridFunction& m);

// Compute the element-wise relative strain for Eringen's finite deformation formulation
void CalcEringenFDRelativeStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    mfem::GridFunction& Eps);

// Compute the element-wise double strain for Eringen's finite deformation formulation
void CalcEringenFDDoubleStrain(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                mfem::GridFunction& Gamma);

// GENERAL NOTE: Here "unsymmetric" in the below finite-deformation functions refers to the symmetry of 
// the computed micromorphic stress measure before any push-forward operation(s)

// Compute the element-wise unsymmetric PK2 stress for Eringen's isotropic finite deformation formulation
void CalcEringenFDUnsymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                    const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& S);

// Compute the element-wise symmetric PK2 stress for Eringen's isotropic finite deformation formulation
void CalcEringenFDSymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                    const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& Sigma);

// Compute the element-wise unsymmetric PK1 stress for Eringen's isotropic finite deformation formulation
void CalcEringenFDUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& P);

// Compute the element-wise symmetric PK1 stress for Eringen's isotropic finite deformation formulation
void CalcEringenFDSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& Pi);

// Compute the element-wise unsymmetric Cauchy stress for Eringen's isotropic finite deformation formulation
void CalcEringenFDUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& sigma);

// Compute the element-wise symmetric Cauchy stress for Eringen's isotropic finite deformation formulation
void CalcEringenFDSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                    const IsotropicMicromorphicMaterial& MicroMat, 
                                    mfem::GridFunction& s);

// Compute the element-wise double stress for Eringen's isotropic finite deformation formulation
void CalcEringenFDDoubleStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                const IsotropicMicromorphicMaterial& MicroMat,
                                mfem::GridFunction& m);

// Returns the total Helmholtz free energy over the domain for the isotropic finite deformation formulation
double GetFDIsotropicMicromorphicHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                                    const IsotropicMicromorphicMaterial &MicroMat);

// Compute the element-wise unsymmetric PK2 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcFungEringenFDUnsymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& S_unsym);

// Compute the element-wise symmetric PK2 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcFungEringenFDSymPK2Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& S_sym);

// Compute the element-wise unsymmetric PK1 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcFungEringenFDUnsymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& P_unsym);

// Compute the element-wise symmetric PK1 stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcFungEringenFDSymPK1Stress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& P_sym);

// Compute the element-wise unsymmetric Cauchy stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcFungEringenFDUnsymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                        const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& sigma);

// Compute the element-wise symmetric Cauchy stress for the exponentially stiffening Fung-Eringen formulation
template<int dim>
void CalcFungEringenFDSymCauchyStress(const mfem::GridFunction& u, const mfem::GridFunction& phi, 
                                        const FungMicromorphicMaterial& MicroMat, 
                                        mfem::GridFunction& s);

// Returns the total Helmholtz free energy over the domain for the Fung micromorphic FD formulation
template<int dim>
double GetFDFungMicromorphicHelmholtzEnergy(const mfem::GridFunction& u, const mfem::GridFunction& phi,
                                            const FungMicromorphicMaterial& MicroMat);

#endif
