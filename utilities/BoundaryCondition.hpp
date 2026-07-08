#ifndef BOUNDARY_CONDITION_HPP
#define BOUNDARY_CONDITION_HPP

#include "mfem.hpp"
#include <functional>

// This file contains a unifying, simplified, boundary condition representation

typedef std::function<void(const mfem::Vector&, double factor, mfem::Vector&)> BCFunction;

enum BCType
{
    Constant,
    Function,
    Point
};

class BoundaryCondition
{
    protected:

        // Boundary condition metadata
        int bdr_attr_;
        int fespace_;
        int comp_;
        BCType bc_type_;
        double val_;
        BCFunction val_func_;

        void VerifyAndSetInputs(const int bdr_attr, const int fespace, const int comp);

    public:

        [[nodiscard]] const int GetBoundaryAttribute() const {return bdr_attr_;}

        [[nodiscard]] const int GetFiniteElementSpace() const {return fespace_;}

        [[nodiscard]] const int GetComponent() const {return comp_;}
        
        [[nodiscard]] BCType GetType() const {return bc_type_;}

        [[nodiscard]] const double GetValue() const;

        [[nodiscard]] BCFunction GetFunction() const;
};

class EssentialBoundaryCondition : public BoundaryCondition
{   
    private:

        mfem::Vector loc_; // Location for point-wise essential boundary condition

    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // fespace and comp start from 0 (i.e. 0, 1, 2, 3 .. etc)
    // comp = -1 will apply the boundary condition to all components of the fespace

    public:

        // Construct an essential boundary condition that's constant along an edge
        EssentialBoundaryCondition(const int bdr_attr, const int fespace, const double val, const int comp = -1);
        
        // Construct an essential boundary condition that is a function of position defined by val_func
        EssentialBoundaryCondition(const int bdr_attr, const int fespace, BCFunction val_func, const int comp = -1);

        // Construct an essential boundary condition for a point at location coords
        EssentialBoundaryCondition(const mfem::Vector& coords, const int fespace, const double val, const int comp = -1);

        [[nodiscard]] const mfem::Vector& GetLocation() const;
 };

class TractionBoundaryCondition : public BoundaryCondition
{
    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // fespace and comp start from 0 (i.e. 0, 1, 2, 3 .. etc)
    // comp = -1 will apply the boundary condition to all components of the fespace

    public:

        // Construct a traction boundary condition that constant along an edge
        TractionBoundaryCondition(const int bdr_attr, const int fespace, const double val, const int comp = -1);

        // Construct a traction boundary condition that is a function of position defined by val_func
        // All components of the boundary traction must be described within val_func
        TractionBoundaryCondition(const int bdr_attr, const int fespace, BCFunction val_func);
};

#endif 
