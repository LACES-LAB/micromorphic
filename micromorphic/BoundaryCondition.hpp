#ifndef BOUNDARYCONDITION_HPP
#define BOUNDARYCONDITION_HPP

#include "mfem.hpp"

typedef double (*FunctionPtr)(double x, double y, double z);

class EssentialBoundaryCondition
{
    private:

        // Metadata 
        int bdr_attr_;
        int fespace_;
        int comp_;
        mfem::Vector location_;

        // Value definition
        double val_;
        FunctionPtr val_func_;

        // Application information
        bool const_val_;
        bool at_point_;
    
    public:

        EssentialBoundaryCondition(const int bdr_attr, const int fespace, const int comp, const double val)
        {
            MFEM_VERIFY(bdr_attr >= 0, "Essential boundary condition boundary attribute must be >= 0.");
            MFEM_VERIFY(fespace >= 0, "Essential boundary condition space must be >= 0.");
            MFEM_VERIFY(comp >= 0, "Essential boundary condition component must be >= 0.");
            
            bdr_attr_ = bdr_attr;
            fespace_ = fespace;
            comp_ = comp;
            val_ = val;
            const_val_ = true;
            at_point_ = false;
        } 
        
        EssentialBoundaryCondition(const int bdr_attr, const int fespace, const int comp, FunctionPtr val_func)
        {
            MFEM_VERIFY(bdr_attr >= 0, "Essential boundary condition boundary attribute must be >= 0.");
            MFEM_VERIFY(fespace >= 0, "Essential boundary condition space must be >= 0.");
            MFEM_VERIFY(comp >= 0, "Essential boundary condition component must be >= 0.");
            
            bdr_attr_ = bdr_attr;
            fespace_ = fespace;
            comp_ = comp;
            val_func_ = val_func;
            const_val_ = false;
            at_point_ = false;
        }

        EssentialBoundaryCondition(const mfem::Vector& coords, const int fespace, const int comp, const double val)
        {
            MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be dimension 2 or 3");
            MFEM_VERIFY(fespace >= 0, "Essential boundary condition space must be >= 0.");
            MFEM_VERIFY(comp >= 0, "Essential boundary condition component must be >= 0.");

            bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
            fespace_ = fespace;
            comp_ = comp;
            location_ = coords;
            val_ = val;
            const_val_ = true;
            at_point_ = true;
        }

        [[nodiscard]] const int GetBoundaryAttribute() const {return bdr_attr_;}

        [[nodiscard]] const int GetFiniteElementSpace() const {return fespace_;}

        [[nodiscard]] const int GetComponent() const {return comp_;}

        [[nodiscard]] const mfem::Vector& GetLocation() const 
        {
            if (at_point_) {return location_;}
            else {MFEM_ABORT("Location requested for non-point essential boundary condition.");}
        }
    
        const bool IsConstantOnBoundaryAttribute() const {return const_val_;}

        const bool AppliesToPoint() const {return at_point_;}

        [[nodiscard]] const double GetValue() const {return val_;}

        [[nodiscard]] const double GetValue(double x, double y, double z) const {return val_func_(x, y, z);}

 };

class TractionBoundaryCondition 
{
    private:

        // Metadata
        int bdr_attr_;
        int fespace_;
        int comp_;

        // This is currently limited to constant values for each boundary attribute
        double val_;

    public:

        TractionBoundaryCondition(int bdr_attr, int fespace, int comp, double val)
        {
            MFEM_VERIFY(bdr_attr >= 0, "Traction boundary condition boundary attribute must be >= 0.");
            MFEM_VERIFY(fespace >= 0, "Traction boundary condition space must be >= 0.");
            MFEM_VERIFY(comp >= 0, "Traction boundary condition component must be >= 0.");
            
            bdr_attr_ = bdr_attr;
            fespace_ = fespace;
            comp_ = comp;
            val_ = val;
        } 

        [[nodiscard]] const int GetBoundaryAttribute() const {return bdr_attr_;}

        [[nodiscard]] const int GetFiniteElementSpace() const {return fespace_;}

        [[nodiscard]] const int GetComponent() const {return comp_;}

        [[nodiscard]] const double GetValue() const {return val_;}
};

#endif 
