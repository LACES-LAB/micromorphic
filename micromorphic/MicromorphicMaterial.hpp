#ifndef MICROMORPHICMATERIAL_HPP
#define MICROMORPHICMATERIAL_HPP

#include "mfem.hpp"
#include <cmath>
#include <iostream>
#include <array>
#include <numeric>

enum Formulation
{
    Mindlin,
    Eringen
};

class MicromorphicMaterial
{
    private:

        // Formulation that describes this material
        Formulation form_;

        // Array of material properties
        std::array<mfem::Coefficient*, 18> parameters;

        // Ordering of material properties for Mindlins's formulation
        // lambda, mu, b1, b2, b3, g1, g2, A1, A2,
        // A3, A4, A5, A8, A10, A11, A13, A14, A15
        
        // Ordering of material properties for Eringen's formulation
        // lambda, mu, eta, nu, kappa, tau, sigma, tau1, tau2,
        // tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11
        
    public:
        
        MicromorphicMaterial() {}

        // Set the micromorphic material properties for Mindlin's formulation
        void SetMindlinProperties(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& b1, 
                                    mfem::Coefficient& b2, mfem::Coefficient& b3, mfem::Coefficient& g1,
                                    mfem::Coefficient& g2, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                                    mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                                    mfem::Coefficient& A8, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                                    mfem::Coefficient& A13, mfem::Coefficient& A14, mfem::Coefficient& A15);

        // Set the micromorphic material properties for Eringen's formulation
        void SetEringenProperties(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& eta, 
                                    mfem::Coefficient& nu, mfem::Coefficient& kappa, mfem::Coefficient& tau, 
                                    mfem::Coefficient& sigma, mfem::Coefficient& tau1, mfem::Coefficient& tau2, 
                                    mfem::Coefficient& tau3, mfem::Coefficient& tau4, mfem::Coefficient& tau5, 
                                    mfem::Coefficient& tau6, mfem::Coefficient& tau7, mfem::Coefficient& tau8, 
                                    mfem::Coefficient& tau9, mfem::Coefficient& tau10, mfem::Coefficient& tau11);

        void CheckPositiveDefinite(mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip);

        [[nodiscard]] mfem::Coefficient* Get_lambda() {return parameters[0];}

        [[nodiscard]] mfem::Coefficient* Get_mu() {return parameters[1];}

        [[nodiscard]] mfem::Coefficient* Get_b1() {return parameters[2];}

        [[nodiscard]] mfem::Coefficient* Get_b2() {return parameters[3];}

        [[nodiscard]] mfem::Coefficient* Get_b3() {return parameters[4];}

        [[nodiscard]] mfem::Coefficient* Get_g1() {return parameters[5];}

        [[nodiscard]] mfem::Coefficient* Get_g2() {return parameters[6];}

        [[nodiscard]] mfem::Coefficient* Get_A1() {return parameters[7];}
        
        [[nodiscard]] mfem::Coefficient* Get_A2() {return parameters[8];}

        [[nodiscard]] mfem::Coefficient* Get_A3() {return parameters[9];}

        [[nodiscard]] mfem::Coefficient* Get_A4() {return parameters[10];}
        
        [[nodiscard]] mfem::Coefficient* Get_A5() {return parameters[11];}

        [[nodiscard]] mfem::Coefficient* Get_A8() {return parameters[12];}

        [[nodiscard]] mfem::Coefficient* Get_A10() {return parameters[13];}

        [[nodiscard]] mfem::Coefficient* Get_A11() {return parameters[14];}

        [[nodiscard]] mfem::Coefficient* Get_A13() {return parameters[15];}
        
        [[nodiscard]] mfem::Coefficient* Get_A14() {return parameters[16];}
        
        [[nodiscard]] mfem::Coefficient* Get_A15() {return parameters[17];}

        [[nodiscard]] mfem::Coefficient* Get_eta() {return parameters[2];}

        [[nodiscard]] mfem::Coefficient* Get_nu() {return parameters[3];}

        [[nodiscard]] mfem::Coefficient* Get_kappa() {return parameters[4];}
        
        [[nodiscard]] mfem::Coefficient* Get_tau() {return parameters[5];}

        [[nodiscard]] mfem::Coefficient* Get_sigma() {return parameters[6];}

        [[nodiscard]] mfem::Coefficient* Get_tau1() {return parameters[7];}

        [[nodiscard]] mfem::Coefficient* Get_tau2() {return parameters[8];}

        [[nodiscard]] mfem::Coefficient* Get_tau3() {return parameters[9];}

        [[nodiscard]] mfem::Coefficient* Get_tau4() {return parameters[10];}

        [[nodiscard]] mfem::Coefficient* Get_tau5() {return parameters[11];}

        [[nodiscard]] mfem::Coefficient* Get_tau6() {return parameters[12];}

        [[nodiscard]] mfem::Coefficient* Get_tau7() {return parameters[13];}

        [[nodiscard]] mfem::Coefficient* Get_tau8() {return parameters[14];}

        [[nodiscard]] mfem::Coefficient* Get_tau9() {return parameters[15];}

        [[nodiscard]] mfem::Coefficient* Get_tau10() {return parameters[16];}

        [[nodiscard]] mfem::Coefficient* Get_tau11() {return parameters[17];}

        Formulation GetMaterialDescription() {return form_;}
};

#endif
