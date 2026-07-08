#ifndef CUSTOM_NONLINEAR_FORM_INTEGRATORS_HPP
#define CUSTOM_NONLINEAR_FORM_INTEGRATORS_HPP

#include "mfem.hpp"

// These classes make the custom nonliear forms aware of the method and prevent 
// cross-linking between the utilities and micromorphic/affine libraries

class CustomNonlinearFormIntegrator : public mfem::NonlinearFormIntegrator
{
    public: 
        virtual void SetTractionCoefficient(mfem::VectorCoefficient* T, 
                                            const bool owns_T = true) = 0;
};

class CustomBlockNonlinearFormIntegrator : public mfem::BlockNonlinearFormIntegrator
{
    public:
        virtual void SetTractionCoefficient(mfem::VectorCoefficient* T, 
                                            const int space, const bool owns_T = true) = 0;
};

#endif
