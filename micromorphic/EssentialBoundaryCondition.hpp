#ifndef ESSENTIALBOUNDARYCONDITION_HPP
#define ESSENTIALBOUNDARYCONDITION_HPP

#include "mfem.hpp"

typedef double (*FunctionPtr)(double x, double y, double z);

class EssentialBoundaryCondition
{
    private:

        int bdr_attr_;
        int fespace_;
        int comp_;
        
        bool const_val_;
        double val_;
        FunctionPtr val_func_;
    
    public:

        EssentialBoundaryCondition(int bdr_attr, int fespace, int comp, double val)
        {
            MFEM_VERIFY(bdr_attr >= 0, "Essential boundary condition boundary attribute must be >= 0.");
            MFEM_VERIFY(fespace >= 0, "Essential boundary condition space must be >= 0.");
            MFEM_VERIFY(comp >= 0, "Essential boundary condition component must be >= 0.");
            
            bdr_attr_ = bdr_attr;
            fespace_ = fespace;
            comp_ = comp;
            
            const_val_ = true;
            val_ = val;
            val_func_ = nullptr;
        } 
        
        EssentialBoundaryCondition(int bdr_attr, int fespace, int comp, FunctionPtr val_func)
        {
            MFEM_VERIFY(bdr_attr >= 0, "Essential boundary condition boundary attribute must be >= 0.");
            MFEM_VERIFY(fespace >= 0, "Essential boundary condition space must be >= 0.");
            MFEM_VERIFY(comp >= 0, "Essential boundary condition component must be >= 0.");
            
            bdr_attr_ = bdr_attr;
            fespace_ = fespace;
            comp_ = comp;

            const_val_ = false;
            val_ = 0.;
            val_func_ = val_func;
        }

        [[nodiscard]] const int GetBoundaryAttribute() const {return bdr_attr_;}

        [[nodiscard]] const int GetFiniteElementSpace() const {return fespace_;}

        [[nodiscard]] const int GetComponent() const {return comp_;}
    
        const bool IsConstantOnBoundaryAttribute() const {return const_val_;}

        [[nodiscard]] const double GetValue() const {return val_;}

        [[nodiscard]] const double GetValue(double x, double y, double z) const {return val_func_(x, y, z);}

};

#endif 
