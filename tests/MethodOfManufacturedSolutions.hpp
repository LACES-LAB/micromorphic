#include "mfem.hpp"
#include "MicromorphicMaterial.hpp"
#include <cmath>
#include <utility>

/*
This file contains functions for method of manufactured 
solutions for micromorphic linear elasticity in 2-D and 3-D.

For the 2-D case displacement field is manufactured to be 

u_i = [x^3, y^3]

and the micro displacement gradient field is manufactured to be

phi_ij = [[x^2, x^2 + y^2],
          [x^2 + y^2, y^2]]

For the 3-D case the displacement field is manufactured to be

u_i = [x^3, y^3, z^2]

and the micro displacement gradient field is manufactured to be 

phi_ij = [[x^2, x^2 + y^2, x^2 + z^2],
          [x^2 + y^2, y^2, y^2 + z^2],
          [x^2 + z^2, y^2 + z^2, z^2]]
*/

// Set the essential boundary conditions with the exact manufactured solution values
void SetBoundaryConditionValues(mfem::GridFunction& exact, mfem::Array<int>& bc_dof_list, mfem::Vector& x);

// Compute the error between the solved-for and exact fields and store it in error
void ComputeError(const mfem::Vector& solved, const mfem::GridFunction& exact, mfem::GridFunction& error);

// Compute the total error between the solved-for and exact fields
double ComputeTotalError(const mfem::Vector& solved, const mfem::Vector& exact);

// Compute the exact displacement field over the domain
void ComputeExactDisplacements(mfem::GridFunction& u_exact);

// Compute the exact micro displacement gradient field over the domain
void ComputeExactMicroDisplacementGradients(mfem::GridFunction& phi_exact);

// Manufacture the right-hand-side f_i vector with the expression to obtain the manufactured solution fields
void Manufacturef(mfem::FiniteElementSpace* u_space, IsotropicMicromorphicMaterial& MicroMat, mfem::Vector& b);

// Manufacture the right-hand-side M_ij vector with the expression to obtain the manufactured solution fields
void ManufacturePsi(mfem::FiniteElementSpace* phi_space, IsotropicMicromorphicMaterial& MicroMat, mfem::Vector& b);

// Compute the BLM residual in the undeformed configuration for the 2-D manufactured solution
void ManufactureMicromorphicBLMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                        MicromorphicMaterial& MicroMat, mfem::Vector& BLM_residual);

// Compute the BAM residual in the undeformed configuration for the 2-D manufactured solution
void ManufactureMicromorphicBAMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                        MicromorphicMaterial& MicroMat, mfem::Vector& BAM_residual);

// Compute the 2-D BLM residual for the affine hyper elastic model
void ManufactureAffineBLMResidual(mfem::FiniteElementSpace& fespace, mfem::Coefficient& mu, 
                                    mfem::Coefficient& lambda, mfem::Vector& BLM_residual);

// Compute the 2-D BLM residual for the affine Fung exponential model
void ManufactureAffineBLMResidual(mfem::FiniteElementSpace& fespace, mfem::Coefficient& a, mfem::Coefficient& A1, 
                                    mfem::Coefficient& A2, mfem::Coefficient& A3, mfem::Coefficient& A4, 
                                    mfem::Coefficient& A5, mfem::Coefficient& A6, mfem::Vector& BLM_residual);
