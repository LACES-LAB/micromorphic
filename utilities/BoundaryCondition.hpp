#ifndef BOUNDARY_CONDITION_HPP
#define BOUNDARY_CONDITION_HPP

#include "mfem.hpp"
#include <functional>
#include <string>
#include <fstream>
#include <iostream>
#include "Enums.hpp"
#include "Material.hpp"
#include "GlobalStaticCondensation.hpp"

// This file contains a unifying, simplified, boundary condition representation

typedef std::function<void(const mfem::Vector&, double, mfem::Vector&)> BCFunction;

class BC
{
    protected:

        // Boundary condition metadata
        int bdr_attr_;
        int fespace_;
        int comp_;
        BCType bc_type_;
        double val_;
        BCFunction val_func_;

        void VerifyAndSetInputs(const int bdr_attr, const int comp);

    public:

        [[nodiscard]] const int GetBoundaryAttribute() const {return bdr_attr_;}

        [[nodiscard]] const int GetFiniteElementSpace() const {return fespace_;}

        [[nodiscard]] const int GetComponent() const {return comp_;}
        
        [[nodiscard]] BCType GetType() const {return bc_type_;}

        [[nodiscard]] const double GetValue() const;

        [[nodiscard]] BCFunction GetFunction() const;
};

class EssentialBC : public BC // EssentialBC exists to be stored as a base pointer
{
    protected:

        mfem::Vector loc_; // Location for point-wise essential boundary condition (only dim entries)
        const mfem::GridFunction* gf_; // Used to pull values for the GridFunction based boundary condition

    public:

        // Get the location of a point-wise boundary condition
        const mfem::Vector& GetLocation() const;

        // Get the GridFunction associated with a BCType::Grid boundary condition
        const mfem::GridFunction& GetGridFunction() const;
};

class DisplacementBC : public EssentialBC
{ 
    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // comp starts from 0 (i.e. 0, 1, 2, 3)
    // comp = -1 will apply the boundary condition to all components of the fespace

    public:

        // Construct an essential boundary condition that's constant along an edge
        DisplacementBC(const int bdr_attr, const double val, const int comp = -1);
        
        // Construct an essential boundary condition that is a function of position defined by val_func
        DisplacementBC(const int bdr_attr, BCFunction val_func);

        // Construct an essential boundary condition for a point at location coords
        DisplacementBC(const mfem::Vector& coords, const double val, const int comp = -1);
};

class MicroDisplacementGradientBC : public EssentialBC
{   
    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // comp starts from 0 (i.e. 0, 1, 2, 3 ... 9)
    // comp = -1 will apply the boundary condition to all components of the fespace

    public:

        // Construct an essential boundary condition that's constant along an edge
        MicroDisplacementGradientBC(const int bdr_attr, const double val, const int comp = -1);
        
        // Construct an essential boundary condition that is a function of position defined by val_func
        MicroDisplacementGradientBC(const int bdr_attr, BCFunction val_func);

        // Construct an essential boundary condition for a point at location coords
        MicroDisplacementGradientBC(const mfem::Vector& coords, const double val, const int comp = -1);

        // Applies the values in GridFunction phi to the boundary attribute 
        // bdr_attr as an essential boundary condition
        MicroDisplacementGradientBC(const int bdr_attr, const mfem::GridFunction& phi);
};

class TractionBC : public BC
{
    // TractionBC exists to be stored as a base pointer
    public:
        virtual ~TractionBC() {}
};

class CauchyTractionBC : public TractionBC
{
    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // comp starts from 0 (i.e. 0, 1, 2, 3 .. etc)
    // comp = -1 will apply the boundary condition to all components of the fespace

    public:

        // Construct a traction boundary condition that constant along an edge
        CauchyTractionBC(const int bdr_attr, const double val, const int comp = -1);

        // Construct a traction boundary condition that is a function of position defined by val_func
        // All components of the boundary traction must be described within val_func
        CauchyTractionBC(const int bdr_attr, BCFunction val_func);
};

class DoubleTractionBC : public TractionBC
{
    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // comp starts from 0 (i.e. 0, 1, 2, 3 .. etc)
    // comp = -1 will apply the boundary condition to all components of the fespace
    public:

        // Construct a traction boundary condition that constant along an edge
        DoubleTractionBC(const int bdr_attr, const double val, const int comp = -1);

        // Construct a traction boundary condition that is a function of position defined by val_func
        // All components of the boundary traction must be described within val_func
        DoubleTractionBC(const int bdr_attr, BCFunction val_func);
};

// These functions are required for writing, reading, and translating the affine H1 displacement gradient 
// into micro displacement gradient boundary conditions that minimize Helmholtz free energy

// grad_u should be element-wise discontinous
void SaveH1DisplacementGradient(const mfem::GridFunction& grad_u, const std::string& grad_u_result_file);

// Reads and populates grad_u with the H1 displacement gradient data stored in grad_u_result_file
void ReadH1DisplacementGradient(const std::string& grad_u_result_file, mfem::GridFunction& grad_u);

// For a given displacement gradient computes the micro displacement gradient that will 
// minimize the Helmholtz free energy function (kappa must be nonzero, nu must be zero)
void CalcEringenMinHelmholtzPhi(const mfem::GridFunction& grad_u, mfem::GridFunction& phi);

// For a given displacement gradient calculates the micro displacement gradient that 
// minimizes the Helmholtz free energy of the physical formulation
void CalcPhysicalMinHelmholtzPhi(const Material& material, const mfem::GridFunction& grad_u, 
                                    mfem::GridFunction& phi);

// Get the boundary vdofs for applying weak boundary conditions (Mindlin's weak formulation only)
void GetBoundaryVDofs(const mfem::Array<int>& bdr_attrs, mfem::FiniteElementSpace* fespace, 
                        mfem::Array<int>& bdr_vdofs);

// Assemble the constraint matrix to impose weak boundary conditions on the micro displacement gradient
void AssembleConstraintMatrix(const mfem::Array<int>& bdr_attrs, mfem::FiniteElementSpace* u_space,
                                mfem::FiniteElementSpace* phi_space, mfem::SparseMatrix& c_mat);

// Estimate the error resulting from weakly imposing the micro displacement gradient boundary condition
const double EstimateConstraintError(GlobalStaticCondensation &cond_sys);

#endif 
