#include "BoundaryCondition.hpp"

using BC = BoundaryCondition;

void BC::VerifyAndSetInputs(const int bdr_attr, const int fespace, const int comp)
{
    MFEM_VERIFY(bdr_attr >= 1, "Boundary attribute must be >= 1 in MFEM.");
    MFEM_VERIFY(fespace >= 0, "Finite element space must be >= 0.");
    MFEM_VERIFY(comp >= -1, "Component must be >= -1.");
    
    bdr_attr_ = bdr_attr;
    fespace_ = fespace;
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

using EBC = EssentialBoundaryCondition;

EBC::EssentialBoundaryCondition(const int bdr_attr, const int fespace, const double val, const int comp)
{
    VerifyAndSetInputs(bdr_attr, fespace, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

EBC::EssentialBoundaryCondition(const int bdr_attr, const int fespace, BCFunction val_func, const int comp)
{
    VerifyAndSetInputs(bdr_attr, fespace, comp);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

EBC::EssentialBoundaryCondition(const mfem::Vector& coords, const int fespace, const double val, const int comp)
{
    MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be dimension 2 or 3");
    MFEM_VERIFY(fespace >= 0, "Essential boundary condition space must be >= 0.");
    MFEM_VERIFY(comp >= -1, "Essential boundary condition component must be >= -1.");

    bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
    fespace_ = fespace;
    comp_ = comp;
    loc_ = coords;
    val_ = val;
    bc_type_ = BCType::Point;
}

const mfem::Vector& EBC::GetLocation() const
{
    if (bc_type_ == BCType::Point) {return loc_;}
    else {MFEM_ABORT("Location requested for non-point boundary condition.");}
}

using TBC = TractionBoundaryCondition;

TBC::TractionBoundaryCondition(const int bdr_attr, const int fespace, const double val, const int comp)
{
    VerifyAndSetInputs(bdr_attr, fespace, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

TBC::TractionBoundaryCondition(const int bdr_attr, const int fespace, BCFunction val_func) 
{
    VerifyAndSetInputs(bdr_attr, fespace, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}
