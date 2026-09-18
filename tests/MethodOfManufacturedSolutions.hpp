#ifndef METHOD_OF_MANUFACTURED_SOLUTIONS_HPP
#define METHOD_OF_MANUFACTURED_SOLTUIONS_HPP

#include "mfem.hpp"
#include "utilities.hpp"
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
template<LinearFormulation form, int dim>
void Manufacturef(mfem::FiniteElementSpace* u_space, MicromorphicIsotropicMaterial& material, mfem::Vector& b);

// Manufacture the right-hand-side M_ij vector with the expression to obtain the manufactured solution fields
template<LinearFormulation form, int dim>
void ManufacturePsi(mfem::FiniteElementSpace* phi_space, MicromorphicIsotropicMaterial& material, mfem::Vector& b);

// Compute the micromorphic BLM residual in the undeformed configuration for the 2-D manufactured solution
template<NonlinearFormulation form, MaterialDescription descr>
void ManufactureMicromorphicBLMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                        Material& material, mfem::Vector& BLM_residual);

// Compute the micromorphic BAM residual in the undeformed configuration for the 2-D manufactured solution
template<NonlinearFormulation form>
void ManufactureMicromorphicBAMResidual(const mfem::Array<mfem::FiniteElementSpace*> fespaces, 
                                        Material& material, mfem::Vector& BAM_residual);

// Compute the affine BLM residual in the undeformed configuration for the 2-D manufactured solution
template<MaterialDescription descr>
void ManufactureAffineBLMResidual(mfem::FiniteElementSpace& fespace, Material& material, mfem::Vector& BLM_residual);

#endif
