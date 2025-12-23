#include "MicromorphicMaterial.hpp"

void MicromorphicMaterial::SetMindlinProperties(mfem::Coefficient &lambda, mfem::Coefficient& mu, mfem::Coefficient& b1, 
                                                mfem::Coefficient& b2, mfem::Coefficient& b3, mfem::Coefficient & g1,
                                                mfem::Coefficient& g2, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                                                mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                                                mfem::Coefficient& A8, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                                                mfem::Coefficient& A13, mfem::Coefficient& A14, mfem::Coefficient& A15)
{
    form_ = Formulation::Mindlin;
    parameters[0] = &lambda;
    parameters[1] = &mu;
    parameters[2] = &b1;
    parameters[3] = &b2;
    parameters[4] = &b3;
    parameters[5] = &g1;
    parameters[6] = &g2;
    parameters[7] = &A1;
    parameters[8] = &A2;
    parameters[9] = &A3;
    parameters[10] = &A4;
    parameters[11] = &A5;
    parameters[12] = &A8;
    parameters[13] = &A10;
    parameters[14] = &A11;
    parameters[15] = &A13;
    parameters[16] = &A14;
    parameters[17] = &A15;
}

void MicromorphicMaterial::SetEringenProperties(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& eta, 
                                                mfem::Coefficient& nu, mfem::Coefficient& kappa, mfem::Coefficient& tau, 
                                                mfem::Coefficient& sigma, mfem::Coefficient& tau1, mfem::Coefficient& tau2, 
                                                mfem::Coefficient& tau3, mfem::Coefficient& tau4, mfem::Coefficient& tau5, 
                                                mfem::Coefficient& tau6, mfem::Coefficient& tau7, mfem::Coefficient& tau8, 
                                                mfem::Coefficient& tau9, mfem::Coefficient& tau10, mfem::Coefficient& tau11)
{
    form_ = Formulation::Eringen;
    parameters[0] = &lambda;
    parameters[1] = &mu;
    parameters[2] = &eta;
    parameters[3] = &nu;
    parameters[4] = &kappa;
    parameters[5] = &tau;
    parameters[6] = &sigma;
    parameters[7] = &tau1;
    parameters[8] = &tau2;
    parameters[9] = &tau3;
    parameters[10] = &tau4;
    parameters[11] = &tau5;
    parameters[12] = &tau6;
    parameters[13] = &tau7;
    parameters[14] = &tau8;
    parameters[15] = &tau9;
    parameters[16] = &tau10;
    parameters[17] = &tau11;
}

void MicromorphicMaterial::CheckPositiveDefinite(mfem::ElementTransformation &Tr, const mfem::IntegrationPoint &ip)
{
    std::array<int, 12> flags;
    flags.fill(0);

    double lambda = parameters[0]->Eval(Tr, ip);
    double mu = parameters[1]->Eval(Tr, ip);

    // Condition 1
    if ((3.*lambda + 2.*mu) < 0.) {flags[0]++;}
        
    // Condition 2
    if (mu < 0.) {flags[1]++;}

    mfem::DenseMatrix T(3,3); // Matrix for some inequalities 

    if (form_ == Formulation::Mindlin)
    {
        double b1 = parameters[2]->Eval(Tr, ip);  
        double b2 = parameters[3]->Eval(Tr, ip);  
        double b3 = parameters[4]->Eval(Tr, ip);  
        double g1 = parameters[5]->Eval(Tr, ip);  
        double g2 = parameters[6]->Eval(Tr, ip);  
        double A1 = parameters[7]->Eval(Tr, ip);  
        double A2 = parameters[8]->Eval(Tr, ip);  
        double A3 = parameters[9]->Eval(Tr, ip);  
        double A4 = parameters[10]->Eval(Tr, ip);  
        double A5 = parameters[11]->Eval(Tr, ip);  
        double A8 = parameters[12]->Eval(Tr, ip);  
        double A10 = parameters[13]->Eval(Tr, ip);
        double A11 = parameters[14]->Eval(Tr, ip);
        double A13 = parameters[15]->Eval(Tr, ip);
        double A14 = parameters[16]->Eval(Tr, ip);    
        double A15 = parameters[17]->Eval(Tr, ip);
        
        // Condition 3
        if (b2 < b3) {flags[2]++;}
        
        // Condition 4
        if ((b2 + b3) < 0.) {flags[3]++;}
        
        // Condition 5
        if ((b2 + b3 + 3.*b1) < 0.) {flags[4]++;}
        
        // Condition 6
        if (((b2 + b3)*mu) < (2.*std::pow(g2, 2))) {flags[5]++;}

        // Condition 7
        double term1 = (3.*b1 + b2 + b3)*(3.*lambda + 2.*mu);
        if ((term1 < std::pow((3.*g1 + 2.*g2), 2))) {flags[6]++;}
        
        // Condition 8
        if ((A10 + 2.*A11) < std::abs(A15 + A13 + A14)) {flags[7]++;}
        
        // Condition 9
        double term2 = std::pow((A15 - A13), 2);
        term2 += std::pow((A13 - A14), 2);
        term2 += std::pow((A14 - A15), 2);
        if ((A10 - A11) < std::sqrt(term2/2.)) {flags[8]++;}

        // Populate matrix T
        T(0,0) = A5 + A1 + 3.*A4 + A10 + A13;
        T(0,1) = 3.*A5 + A8 + A2 + A11 + A14;
        T(0,2) = 3.*A1 + A2 + A3 + A11 + A15;
        T(1,0) = 3.*A5 + A1 + A4 + A11 + A14;
        T(1,1) = A5 + 3.*A8 + A2 + A10 + A15;
        T(1,2) = A1 + 3.*A2 + A3 + A11 + A13;
        T(2,0) = A5 + 3.*A1 + A4 + A11 + A15;
        T(2,1) = A5 + A8 + 3.*A2 + A11 + A13;
        T(2,2) = A1 + A2 + 3.*A3 + A10 + A14;
    }
    else if (form_ == Formulation::Eringen)
    {
        double eta = parameters[2]->Eval(Tr, ip);
        double nu =  parameters[3]->Eval(Tr, ip);
        double kappa = parameters[4]->Eval(Tr, ip);
        double tau = parameters[5]->Eval(Tr, ip);
        double sigma = parameters[6]->Eval(Tr, ip);
        double tau1 = parameters[7]->Eval(Tr, ip);
        double tau2 = parameters[8]->Eval(Tr, ip);
        double tau3 = parameters[9]->Eval(Tr, ip);
        double tau4 = parameters[10]->Eval(Tr, ip);
        double tau5 = parameters[11]->Eval(Tr, ip);
        double tau6 = parameters[12]->Eval(Tr, ip);
        double tau7 = parameters[13]->Eval(Tr, ip);
        double tau8 = parameters[14]->Eval(Tr, ip);
        double tau9 = parameters[15]->Eval(Tr, ip);
        double tau10 = parameters[16]->Eval(Tr, ip);
        double tau11 = parameters[17]->Eval(Tr, ip);

        // Condition 3
        if (kappa < nu) {flags[2]++;}
        
        // Condition 4
        if ((kappa + nu) < (2.*sigma)) {flags[3]++;}
        
        // Condition 5
        if ((kappa + nu + 3.*eta) < std::pow((3.*tau + 2.*sigma), 2)) {flags[4]++;}
        
        // Condition 6
        if (((kappa + nu - 2.*sigma)*mu) < (2.*std::pow(sigma, 2))) {flags[5]++;}

        // Condition 7
        double term1 = (kappa + nu + 3.*eta - 3.*tau - 2.*sigma)*(3.*lambda + 2.*mu);
        if ((term1 < std::pow((3.*tau + 2.*sigma), 2))) {flags[6]++;}
        
        // Condition 8
        if ((tau7 + 2.*tau8) < std::abs(tau9 + tau10 + tau11)) {flags[7]++;}
        
        // Condition 9
        double term2 = std::pow((tau9 - tau10), 2);
        term2 += std::pow((tau10 - tau11), 2);
        term2 += std::pow((tau11 - tau9), 2);
        if ((tau7 - tau10) < std::sqrt(term2/2.)) {flags[8]++;}

        // Populate matrix T
        T(0,0) = tau1 + tau2 + 3.*tau3 + tau7 + tau10;
        T(0,1) = 3.*tau1 + tau4 + tau5 + tau8 + tau11;
        T(0,2) = 3.*tau2 + tau5 + tau6 + tau8 + tau9;
        T(1,0) = 3.*tau1 + tau2 + tau3 + tau8 + tau11;
        T(1,1) = tau1 + 3.*tau4 + tau5 + tau7 + tau9;
        T(1,2) = tau2 + 3.*tau5 + tau6 + tau8 + tau10;
        T(2,0) = tau1 + 3.*tau2 + tau3 + tau8 + tau9;
        T(2,1) = tau1 + tau4 + 3.*tau5 + tau8 + tau10;
        T(2,2) = tau2 + tau5 + 3.*tau6 + tau7 + tau11;
    }

    // Condition 10
    double Trace_T = T(0,0) + T(1,1) + T(2,2);
    if (Trace_T < 0.) {flags[9]++;}
    
    // Condition 11
    double Trace_Cofac_T = T(1,1)*T(2,2) - T(1,2)*T(2,1);
    Trace_Cofac_T += T(0,0)*T(2,2) - T(0,2)*T(2,0);
    Trace_Cofac_T += T(0,0)*T(1,1) - T(0,1)*T(1,0);
    if (Trace_Cofac_T < 0.) {flags[10]++;}

    // Condition 12
    double det = T(0,0)*T(1,1)*T(2,2);
    det += T(0,1)*T(1,2)*T(2,0);
    det += T(0,2)*T(1,0)*T(2,1);
    det -= T(0,0)*T(1,2)*T(2,1);
    det -= T(0,1)*T(1,0)*T(2,2);
    det -= T(0,2)*T(1,1)*T(2,0);
    if (det < 0.) {flags[11]++;}

    if (std::accumulate(flags.begin(), flags.end(), 0) > 0)
    {
        std::cout << "The following conditions to guarantee positive definiteness\n";
        std::cout << "of the strain energy function have not been met: ";
        
        int count = 0;
        for (int ii=0; ii<flags.size(); ii++)
        {
            if (flags[ii] == 1 && count == 0)
            {
                std::cout << (ii+1);
                count++;
            }
            else if (flags[ii] == 1 && count > 0)
            {
                std::cout << ", " << (ii+1);
                count++;
            }
        }
        std::cout << "\n";
    }
}
