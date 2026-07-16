#ifndef BOUNDARY_CONDITION_HPP
#define BOUNDARY_CONDITION_HPP

#include "mfem.hpp"
#include <functional>

// This file contains a unifying, simplified, boundary condition representation

typedef std::function<void(const mfem::Vector&, double, mfem::Vector&)> BCFunction;

enum BCType
{
    Constant,
    Function,
    Point
};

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

class EssentialBC : public BC
{
    // EssentialBC exists to be stored as a base pointer
    public:
        virtual const mfem::Vector& GetLocation() const = 0;
        virtual ~EssentialBC() {}
};

class DisplacementBC : public EssentialBC
{   
    private:

        mfem::Vector loc_; // Location for point-wise essential boundary condition

    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // comp starts from 0 (i.e. 0, 1, 2, 3 .. etc)
    // comp = -1 will apply the boundary condition to all components of the fespace

    public:

        // Construct an essential boundary condition that's constant along an edge
        DisplacementBC(const int bdr_attr, const double val, const int comp = -1);
        
        // Construct an essential boundary condition that is a function of position defined by val_func
        DisplacementBC(const int bdr_attr, BCFunction val_func, const int comp = -1);

        // Construct an essential boundary condition for a point at location coords
        DisplacementBC(const mfem::Vector& coords, const double val, const int comp = -1);

        [[nodiscard]] const mfem::Vector& GetLocation() const override;
};

class MicroDisplacementGradientBC : public EssentialBC
{   
    private:

        mfem::Vector loc_; // Location for point-wise essential boundary condition

    // bdr_attr starts from 1 (i.e. 1, 2, 3 .. etc)
    // comp starts from 0 (i.e. 0, 1, 2, 3 .. etc)
    // comp = -1 will apply the boundary condition to all components of the fespace

    public:

        // Construct an essential boundary condition that's constant along an edge
        MicroDisplacementGradientBC(const int bdr_attr, const double val, const int comp = -1);
        
        // Construct an essential boundary condition that is a function of position defined by val_func
        MicroDisplacementGradientBC(const int bdr_attr, BCFunction val_func, const int comp = -1);

        // Construct an essential boundary condition for a point at location coords
        MicroDisplacementGradientBC(const mfem::Vector& coords, const double val, const int comp = -1);

        [[nodiscard]] const mfem::Vector& GetLocation() const override;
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

#endif 
