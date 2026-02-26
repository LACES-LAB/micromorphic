#include "MicromorphicMaterial.hpp"

using IMM = IsotropicMicromorphicMaterial;

void IMM::SetMindlinProps(mfem::Coefficient &lambda, mfem::Coefficient& mu, mfem::Coefficient& b1, 
                                mfem::Coefficient& b2, mfem::Coefficient& b3, mfem::Coefficient & g1,
                                mfem::Coefficient& g2, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                                mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                                mfem::Coefficient& A8, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                                mfem::Coefficient& A13, mfem::Coefficient& A14, mfem::Coefficient& A15)
{
    mat_des_ = MaterialDescription::IsotropicMindlin;
    params_.insert({"lambda", &lambda});
    params_.insert({"mu", &mu});
    params_.insert({"b1", &b1});
    params_.insert({"b2", &b2});
    params_.insert({"b3", &b3});
    params_.insert({"g1", &g1});
    params_.insert({"g2", &g2});
    params_.insert({"A1", &A1});
    params_.insert({"A2", &A2});
    params_.insert({"A3", &A3});
    params_.insert({"A4", &A4});
    params_.insert({"A5", &A5});
    params_.insert({"A8", &A8});
    params_.insert({"A10", &A10});
    params_.insert({"A11", &A11});
    params_.insert({"A13", &A13});
    params_.insert({"A14", &A14});
    params_.insert({"A15", &A15});
}

void IMM::SetEringenProps(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& eta, 
                            mfem::Coefficient& nu, mfem::Coefficient& kappa, mfem::Coefficient& tau, 
                            mfem::Coefficient& sigma, mfem::Coefficient& tau1, mfem::Coefficient& tau2, 
                            mfem::Coefficient& tau3, mfem::Coefficient& tau4, mfem::Coefficient& tau5, 
                            mfem::Coefficient& tau6, mfem::Coefficient& tau7, mfem::Coefficient& tau8, 
                            mfem::Coefficient& tau9, mfem::Coefficient& tau10, mfem::Coefficient& tau11)
{
    mat_des_ = MaterialDescription::IsotropicEringen;
    params_.insert({"lambda", &lambda});
    params_.insert({"mu", &mu});
    params_.insert({"eta", &eta});
    params_.insert({"nu", &nu});
    params_.insert({"kappa", &kappa});
    params_.insert({"tau", &tau});
    params_.insert({"sigma", &sigma});
    params_.insert({"tau1", &tau1});
    params_.insert({"tau2", &tau2});
    params_.insert({"tau3", &tau3});
    params_.insert({"tau4", &tau4});
    params_.insert({"tau5", &tau5});
    params_.insert({"tau6", &tau6});
    params_.insert({"tau7", &tau7});
    params_.insert({"tau8", &tau8});
    params_.insert({"tau9", &tau9});
    params_.insert({"tau10", &tau10});
    params_.insert({"tau11", &tau11});
}

void IMM::CheckPositiveDefinite(mfem::ElementTransformation &Tr, const mfem::IntegrationPoint &ip)
{
    std::array<int, 12> flags;
    flags.fill(0);

    double lambda = params_["lambda"]->Eval(Tr, ip);
    double mu = params_["mu"]->Eval(Tr, ip);

    // Condition 1
    if ((3.*lambda + 2.*mu) < 0.) {flags[0]++;}
        
    // Condition 2
    if (mu < 0.) {flags[1]++;}

    mfem::DenseMatrix T(3,3); // Matrix for some inequalities 

    if (mat_des_ == MaterialDescription::IsotropicMindlin)
    {
        double b1 = params_["b1"]->Eval(Tr, ip);  
        double b2 = params_["b2"]->Eval(Tr, ip);  
        double b3 = params_["b3"]->Eval(Tr, ip);  
        double g1 = params_["g1"]->Eval(Tr, ip);  
        double g2 = params_["g2"]->Eval(Tr, ip);  
        double A1 = params_["A1"]->Eval(Tr, ip);  
        double A2 = params_["A2"]->Eval(Tr, ip);  
        double A3 = params_["A3"]->Eval(Tr, ip);  
        double A4 = params_["A4"]->Eval(Tr, ip);  
        double A5 = params_["A5"]->Eval(Tr, ip);  
        double A8 = params_["A8"]->Eval(Tr, ip);  
        double A10 = params_["A10"]->Eval(Tr, ip);
        double A11 = params_["A11"]->Eval(Tr, ip);
        double A13 = params_["A13"]->Eval(Tr, ip);
        double A14 = params_["A14"]->Eval(Tr, ip);    
        double A15 = params_["A15"]->Eval(Tr, ip);
        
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
        if ((A10 + 2.*A11) < std::abs(A13 + A14 + A15)) {flags[7]++;}
        
        // Condition 9
        double term2 = std::pow((A13 - A14), 2);
        term2 += std::pow((A14 - A15), 2);
        term2 += std::pow((A15 - A13), 2);
        if ((A10 - A11) < std::sqrt(term2/2.)) {flags[8]++;}

        // Populate matrix T
        T(0,0) = A1 + A2 + 3.*A3 + A10 + A14;
        T(0,1) = 3.*A1 + A4 + A5 + A11 + A15;
        T(0,2) = 3.*A2 + A5 + A8 + A11 + A13;
        T(1,0) = 3.*A1 + A2 + A3 + A11 + A15;
        T(1,1) = A1 + 3.*A4 + A5 + A10 + A13;
        T(1,2) = A2 + 3.*A5 + A8 + A11 + A14;
        T(2,0) = A1 + 3.*A2 + A3 + A11 + A13;
        T(2,1) = A1 + A4 + 3.*A5 + A11 + A14;
        T(2,2) = A2 + A5 + 3.*A8 + A10 + A15;
    }
    else if (mat_des_ == MaterialDescription::IsotropicEringen)
    {
        double eta = params_["eta"]->Eval(Tr, ip);
        double nu =  params_["nu"]->Eval(Tr, ip);
        double kappa = params_["kappa"]->Eval(Tr, ip);
        double tau = params_["tau"]->Eval(Tr, ip);
        double sigma = params_["sigma"]->Eval(Tr, ip);
        double tau1 = params_["tau1"]->Eval(Tr, ip);
        double tau2 = params_["tau2"]->Eval(Tr, ip);
        double tau3 = params_["tau3"]->Eval(Tr, ip);
        double tau4 = params_["tau4"]->Eval(Tr, ip);
        double tau5 = params_["tau5"]->Eval(Tr, ip);
        double tau6 = params_["tau6"]->Eval(Tr, ip);
        double tau7 = params_["tau7"]->Eval(Tr, ip);
        double tau8 = params_["tau8"]->Eval(Tr, ip);
        double tau9 = params_["tau9"]->Eval(Tr, ip);
        double tau10 = params_["tau10"]->Eval(Tr, ip);
        double tau11 = params_["tau11"]->Eval(Tr, ip);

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
        mfem::out << "The following conditions to guarantee positive definiteness\n";
        mfem::out << "of the strain energy function have not been met: ";
        
        int count = 0;
        for (int i=0; i<flags.size(); i++)
        {
            if (flags[i] == 1 && count == 0)
            {
                mfem::out << (i+1);
                count++;
            }
            else if (flags[i] == 1 && count > 0)
            {
                mfem::out << ", " << (i+1);
                count++;
            }
        }
        mfem::out << "\n";
    }
}

using FMM = FungMicromorphicMaterial;

void FMM::Set2DFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6)
{
    mat_des_ = MaterialDescription::FungEringen2D;
    params_.insert({"a", &a});
    params_.insert({"A1", &A1});
    params_.insert({"A2", &A2});
    params_.insert({"A3", &A3});
    params_.insert({"A4", &A4});
    params_.insert({"A5", &A5});
    params_.insert({"A6", &A6});
}

void FMM::Set3DFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A6, mfem::Coefficient& A7, mfem::Coefficient& A8, 
                            mfem::Coefficient& A9, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                            mfem::Coefficient& A12, mfem::Coefficient& A13, mfem::Coefficient& A14, 
                            mfem::Coefficient& A15, mfem::Coefficient& A16, mfem::Coefficient& A17, 
                            mfem::Coefficient& A18, mfem::Coefficient& A19, mfem::Coefficient& A20, 
                            mfem::Coefficient& A21)
{
    mat_des_ = MaterialDescription::FungEringen3D;
    params_.insert({"a", &a});
    params_.insert({"A1", &A1});
    params_.insert({"A2", &A2});
    params_.insert({"A3", &A3});
    params_.insert({"A4", &A4});
    params_.insert({"A5", &A5});
    params_.insert({"A6", &A6});
    params_.insert({"A7", &A7});
    params_.insert({"A8", &A8});
    params_.insert({"A9", &A9});
    params_.insert({"A10", &A10});
    params_.insert({"A11", &A11});
    params_.insert({"A12", &A12});
    params_.insert({"A13", &A13});
    params_.insert({"A14", &A14});
    params_.insert({"A15", &A15});
    params_.insert({"A16", &A16});
    params_.insert({"A17", &A17});
    params_.insert({"A18", &A18});
    params_.insert({"A19", &A19});
    params_.insert({"A20", &A20});
    params_.insert({"A21", &A21});
}

void FMM::SetEringenProps(mfem::Coefficient& eta, mfem::Coefficient& nu, mfem::Coefficient& kappa, 
                                mfem::Coefficient& tau, mfem::Coefficient& sigma, mfem::Coefficient& tau1, 
                                mfem::Coefficient& tau2, mfem::Coefficient& tau3, mfem::Coefficient& tau4, 
                                mfem::Coefficient& tau5, mfem::Coefficient& tau6, mfem::Coefficient& tau7, 
                                mfem::Coefficient& tau8, mfem::Coefficient& tau9, mfem::Coefficient& tau10, 
                                mfem::Coefficient& tau11)
{
    params_.insert({"eta", &eta});
    params_.insert({"nu", &nu});
    params_.insert({"kappa", &kappa});
    params_.insert({"tau", &tau});
    params_.insert({"sigma", &sigma});
    params_.insert({"tau1", &tau1});
    params_.insert({"tau2", &tau2});
    params_.insert({"tau3", &tau3});
    params_.insert({"tau4", &tau4});
    params_.insert({"tau5", &tau5});
    params_.insert({"tau6", &tau6});
    params_.insert({"tau7", &tau7});
    params_.insert({"tau8", &tau8});
    params_.insert({"tau9", &tau9});
    params_.insert({"tau10", &tau10});
    params_.insert({"tau11", &tau11});
}
