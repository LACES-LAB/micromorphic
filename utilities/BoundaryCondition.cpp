#include "BoundaryCondition.hpp"

void BC::VerifyAndSetInputs(const int bdr_attr, const int comp)
{
    MFEM_VERIFY(bdr_attr >= 1, "Boundary attribute must be >= 1 in MFEM.");
    MFEM_VERIFY(comp >= -1, "Component must be >= -1.");
    
    bdr_attr_ = bdr_attr;
    comp_ = comp;
}

const double BC::GetValue() const 
{
    if (bc_type_ == BCType::Constant || bc_type_ == BCType::Point) {return val_;}
    else {MFEM_ABORT("Value requested for function boundary condition.");}
}

BCFunction BC::GetFunction() const 
{
    if (bc_type_ == BCType::Function) {return val_func_;}
    else {MFEM_ABORT("Function requested for constant boundary condition.");}
}

DisplacementBC::DisplacementBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

DisplacementBC::DisplacementBC(const int bdr_attr, BCFunction val_func, const int comp)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, comp);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

DisplacementBC::DisplacementBC(const mfem::Vector& coords, const double val, const int comp)
{
    MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be 2-D or 3-D");
    MFEM_VERIFY(comp >= -1, "Essential boundary condition component must be >= -1.");

    fespace_ = 0;
    bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
    comp_ = comp;
    loc_ = coords;
    val_ = val;
    bc_type_ = BCType::Point;
}

const mfem::Vector& DisplacementBC::GetLocation() const
{
    if (bc_type_ == BCType::Point) {return loc_;}
    else {MFEM_ABORT("Location requested for non-point boundary condition.");}
}

using MDGBC = MicroDisplacementGradientBC;

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, BCFunction val_func, const int comp)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, comp);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

MDGBC::MicroDisplacementGradientBC(const mfem::Vector& coords, const double val, const int comp)
{
    MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be dimension 2 or 3");
    MFEM_VERIFY(comp >= -1, "Essential boundary condition component must be >= -1.");

    fespace_ = 1;
    bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
    comp_ = comp;
    loc_ = coords;
    val_ = val;
    bc_type_ = BCType::Point;
}

const mfem::Vector& MDGBC::GetLocation() const
{
    if (bc_type_ == BCType::Point) {return loc_;}
    else {MFEM_ABORT("Location requested for non-point boundary condition.");}
}

CauchyTractionBC::CauchyTractionBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

CauchyTractionBC::CauchyTractionBC(const int bdr_attr, BCFunction val_func) 
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

DoubleTractionBC::DoubleTractionBC(const int bdr_attr, const double val, const int comp)
{
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

DoubleTractionBC::DoubleTractionBC(const int bdr_attr, BCFunction val_func) 
{
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}
