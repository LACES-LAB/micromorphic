#include "Material.hpp"

AffineIsotropicMaterial::AffineIsotropicMaterial(double lambda, double mu)
{
    mat_des_ = MaterialDescription::AffineIsotropic;
    owns_coeffs_ = true;
    
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(lambda));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(mu));
    
    params_.insert({"lambda", coeffs_[0].get()});
    params_.insert({"mu", coeffs_[1].get()});
}

AffineIsotropicMaterial::AffineIsotropicMaterial(mfem::Coefficient& lambda, mfem::Coefficient& mu)
{
    mat_des_ = MaterialDescription::AffineIsotropic;
    owns_coeffs_ = false;
    
    params_.insert({"lambda", &lambda});
    params_.insert({"mu", &mu});
}

using AFM = AffineFungMaterial;

AFM::AffineFungMaterial(double a, double A1, double A2, double A3, double A4, double A5, double A6)
{
    mat_des_ = MaterialDescription::AffineFung;
    owns_coeffs_ = true;

    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(a));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A4));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A5));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A6));

    params_.insert({"a", coeffs_[0].get()});
    params_.insert({"A1", coeffs_[1].get()});
    params_.insert({"A2", coeffs_[2].get()});
    params_.insert({"A3", coeffs_[3].get()});
    params_.insert({"A4", coeffs_[4].get()});
    params_.insert({"A5", coeffs_[5].get()});
    params_.insert({"A6", coeffs_[6].get()});
}

AFM::AffineFungMaterial(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                        mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                        mfem::Coefficient& A6)
{
    mat_des_ = MaterialDescription::AffineFung;
    owns_coeffs_ = false;

    params_.insert({"a", &a});
    params_.insert({"A1", &A1});
    params_.insert({"A2", &A2});
    params_.insert({"A3", &A3});
    params_.insert({"A4", &A4});
    params_.insert({"A5", &A5});
    params_.insert({"A6", &A6});
}

AFM::AffineFungMaterial(double a, double A1, double A2, double A3, double A4, double A5, double A6, 
                        double A7, double A8, double A9, double A10, double A11, double A12, 
                        double A13, double A14, double A15, double A16, double A17, double A18, 
                        double A19, double A20, double A21)
{
    mat_des_ = MaterialDescription::AffineFung;
    owns_coeffs_ = true;

    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(a));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A4));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A5));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A6));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A7));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A8));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A9));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A10));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A11));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A12));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A13));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A14));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A15));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A16));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A17));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A18));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A19));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A20));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A21));

    params_.insert({"a", coeffs_[0].get()});
    params_.insert({"A1", coeffs_[1].get()});
    params_.insert({"A2", coeffs_[2].get()});
    params_.insert({"A3", coeffs_[3].get()});
    params_.insert({"A4", coeffs_[4].get()});
    params_.insert({"A5", coeffs_[5].get()});
    params_.insert({"A6", coeffs_[6].get()});
    params_.insert({"A7", coeffs_[7].get()});
    params_.insert({"A8", coeffs_[8].get()});
    params_.insert({"A9", coeffs_[9].get()});
    params_.insert({"A10", coeffs_[10].get()});
    params_.insert({"A11", coeffs_[11].get()});
    params_.insert({"A12", coeffs_[12].get()});
    params_.insert({"A13", coeffs_[13].get()});
    params_.insert({"A14", coeffs_[14].get()});
    params_.insert({"A15", coeffs_[15].get()});
    params_.insert({"A16", coeffs_[16].get()});
    params_.insert({"A17", coeffs_[17].get()});
    params_.insert({"A18", coeffs_[18].get()});
    params_.insert({"A19", coeffs_[19].get()});
    params_.insert({"A20", coeffs_[20].get()});
    params_.insert({"A21", coeffs_[21].get()});
}

AFM::AffineFungMaterial(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                        mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                        mfem::Coefficient& A6, mfem::Coefficient& A7, mfem::Coefficient& A8, 
                        mfem::Coefficient& A9, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                        mfem::Coefficient& A12, mfem::Coefficient& A13, mfem::Coefficient& A14, 
                        mfem::Coefficient& A15, mfem::Coefficient& A16, mfem::Coefficient& A17, 
                        mfem::Coefficient& A18, mfem::Coefficient& A19, mfem::Coefficient& A20, 
                        mfem::Coefficient& A21)
{
    mat_des_ = MaterialDescription::AffineFung;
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

using MIM = MicromorphicIsotropicMaterial;

void MIM::SetMindlinProps(double lambda, double mu, double b1, double b2, double b3, double g1,
                            double g2, double A1, double A2, double A3, double A4, double A5, 
                            double A8, double A10, double A11, double A13, double A14, double A15)
{
    mat_des_ = MaterialDescription::MicromorphicIsotropic;
    formulation_ = IsotropicFormulation::Mindlin;
    owns_coeffs_ = true;

    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(lambda));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(mu));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(b1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(b2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(b3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(g1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(g2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A4));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A5));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A8));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A10));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A11));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A13));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A14));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A15));

    params_.insert({"lambda", coeffs_[0].get()});
    params_.insert({"mu", coeffs_[1].get()});
    params_.insert({"b1", coeffs_[2].get()});
    params_.insert({"b2", coeffs_[3].get()});
    params_.insert({"b3", coeffs_[4].get()});
    params_.insert({"g1", coeffs_[5].get()});
    params_.insert({"g2", coeffs_[6].get()});
    params_.insert({"A1", coeffs_[7].get()});
    params_.insert({"A2", coeffs_[8].get()});
    params_.insert({"A3", coeffs_[9].get()});
    params_.insert({"A4", coeffs_[10].get()});
    params_.insert({"A5", coeffs_[11].get()});
    params_.insert({"A8", coeffs_[12].get()});
    params_.insert({"A10", coeffs_[13].get()});
    params_.insert({"A11", coeffs_[14].get()});
    params_.insert({"A13", coeffs_[15].get()});
    params_.insert({"A14", coeffs_[16].get()});
    params_.insert({"A15", coeffs_[17].get()});
}

void MIM::SetMindlinProps(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& b1, 
                            mfem::Coefficient& b2, mfem::Coefficient& b3, mfem::Coefficient& g1,
                            mfem::Coefficient& g2, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                            mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                            mfem::Coefficient& A8, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                            mfem::Coefficient& A13, mfem::Coefficient& A14, mfem::Coefficient& A15)
{
    mat_des_ = MaterialDescription::MicromorphicIsotropic;
    formulation_ = IsotropicFormulation::Mindlin;
    owns_coeffs_ = false;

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

void MIM::SetEringenProps(double lambda, double mu, double eta, double nu, double kappa, double tau, 
                            double sigma, double tau1, double tau2, double tau3, double tau4, double tau5, 
                            double tau6, double tau7, double tau8, double tau9, double tau10, double tau11)
{
    mat_des_ = MaterialDescription::MicromorphicIsotropic;
    formulation_ = IsotropicFormulation::Eringen;
    owns_coeffs_ = true;

    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(lambda));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(mu));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(eta));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(nu));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(kappa));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(sigma));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau4));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau5));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau6));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau7));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau8));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau9));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau10));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau11));

    params_.insert({"lambda", coeffs_[0].get()});
    params_.insert({"mu", coeffs_[1].get()});
    params_.insert({"eta", coeffs_[2].get()});
    params_.insert({"nu", coeffs_[3].get()});
    params_.insert({"kappa", coeffs_[4].get()});
    params_.insert({"tau", coeffs_[5].get()});
    params_.insert({"sigma", coeffs_[6].get()});
    params_.insert({"tau1", coeffs_[7].get()});
    params_.insert({"tau2", coeffs_[8].get()});
    params_.insert({"tau3", coeffs_[9].get()});
    params_.insert({"tau4", coeffs_[10].get()});
    params_.insert({"tau5", coeffs_[11].get()});
    params_.insert({"tau6", coeffs_[12].get()});
    params_.insert({"tau7", coeffs_[13].get()});
    params_.insert({"tau8", coeffs_[14].get()});
    params_.insert({"tau9", coeffs_[15].get()});
    params_.insert({"tau10", coeffs_[16].get()});
    params_.insert({"tau11", coeffs_[17].get()});
}

void MIM::SetEringenProps(mfem::Coefficient& lambda, mfem::Coefficient& mu, mfem::Coefficient& eta, 
                            mfem::Coefficient& nu, mfem::Coefficient& kappa, mfem::Coefficient& tau, 
                            mfem::Coefficient& sigma, mfem::Coefficient& tau1, mfem::Coefficient& tau2, 
                            mfem::Coefficient& tau3, mfem::Coefficient& tau4, mfem::Coefficient& tau5, 
                            mfem::Coefficient& tau6, mfem::Coefficient& tau7, mfem::Coefficient& tau8, 
                            mfem::Coefficient& tau9, mfem::Coefficient& tau10, mfem::Coefficient& tau11)
{
    mat_des_ = MaterialDescription::MicromorphicIsotropic;
    formulation_ = IsotropicFormulation::Eringen;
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

void MIM::CheckPositiveDefinite(mfem::ElementTransformation& Tr, const mfem::IntegrationPoint& ip)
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

    if (formulation_ == IsotropicFormulation::Mindlin)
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
    else if (formulation_ == IsotropicFormulation::Eringen)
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
        if ((kappa + nu + 3.*eta) < (3.*tau + 2.*sigma)) {flags[4]++;}
        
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

using MFM = MicromorphicFungMaterial;

void MFM::SetFungProps(double a, double A1, double A2, double A3, double A4, double A5, double A6)
{
    mat_des_ = MaterialDescription::MicromorphicFung;
    owns_coeffs_ = true;

    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(a));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A4));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A5));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A6));

    params_.insert({"a", coeffs_[0].get()});
    params_.insert({"A1", coeffs_[1].get()});
    params_.insert({"A2", coeffs_[2].get()});
    params_.insert({"A3", coeffs_[3].get()});
    params_.insert({"A4", coeffs_[4].get()});
    params_.insert({"A5", coeffs_[5].get()});
    params_.insert({"A6", coeffs_[6].get()});
}

void MFM::SetFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                        mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                        mfem::Coefficient& A6)
{
    mat_des_ = MaterialDescription::MicromorphicFung;
    owns_coeffs_ = false;

    params_.insert({"a", &a});
    params_.insert({"A1", &A1});
    params_.insert({"A2", &A2});
    params_.insert({"A3", &A3});
    params_.insert({"A4", &A4});
    params_.insert({"A5", &A5});
    params_.insert({"A6", &A6});
}

void MFM::SetFungProps(double a, double A1, double A2, double A3, double A4, double A5, double A6, 
                        double A7, double A8, double A9, double A10, double A11, double A12, 
                        double A13, double A14, double A15, double A16, double A17, double A18, 
                        double A19, double A20, double A21)
{
    mat_des_ = MaterialDescription::MicromorphicFung;
    owns_coeffs_ = true;

    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(a));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A4));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A5));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A6));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A7));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A8));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A9));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A10));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A11));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A12));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A13));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A14));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A15));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A16));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A17));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A18));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A19));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A20));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(A21));

    params_.insert({"a", coeffs_[0].get()});
    params_.insert({"A1", coeffs_[1].get()});
    params_.insert({"A2", coeffs_[2].get()});
    params_.insert({"A3", coeffs_[3].get()});
    params_.insert({"A4", coeffs_[4].get()});
    params_.insert({"A5", coeffs_[5].get()});
    params_.insert({"A6", coeffs_[6].get()});
    params_.insert({"A7", coeffs_[7].get()});
    params_.insert({"A8", coeffs_[8].get()});
    params_.insert({"A9", coeffs_[9].get()});
    params_.insert({"A10", coeffs_[10].get()});
    params_.insert({"A11", coeffs_[11].get()});
    params_.insert({"A12", coeffs_[12].get()});
    params_.insert({"A13", coeffs_[13].get()});
    params_.insert({"A14", coeffs_[14].get()});
    params_.insert({"A15", coeffs_[15].get()});
    params_.insert({"A16", coeffs_[16].get()});
    params_.insert({"A17", coeffs_[17].get()});
    params_.insert({"A18", coeffs_[18].get()});
    params_.insert({"A19", coeffs_[19].get()});
    params_.insert({"A20", coeffs_[20].get()});
    params_.insert({"A21", coeffs_[21].get()});
}

void MFM::SetFungProps(mfem::Coefficient& a, mfem::Coefficient& A1, mfem::Coefficient& A2, 
                        mfem::Coefficient& A3, mfem::Coefficient& A4, mfem::Coefficient& A5, 
                        mfem::Coefficient& A6, mfem::Coefficient& A7, mfem::Coefficient& A8, 
                        mfem::Coefficient& A9, mfem::Coefficient& A10, mfem::Coefficient& A11, 
                        mfem::Coefficient& A12, mfem::Coefficient& A13, mfem::Coefficient& A14, 
                        mfem::Coefficient& A15, mfem::Coefficient& A16, mfem::Coefficient& A17, 
                        mfem::Coefficient& A18, mfem::Coefficient& A19, mfem::Coefficient& A20, 
                        mfem::Coefficient& A21)
{
    mat_des_ = MaterialDescription::MicromorphicFung;
    owns_coeffs_ = false;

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

void MFM::SetEringenProps(double eta, double nu, double kappa, double tau, double sigma, double tau1, 
                            double tau2, double tau3, double tau4, double tau5, double tau6, double tau7, 
                            double tau8, double tau9, double tau10, double tau11)
{
    if (params_.empty()) {MFEM_ABORT("Fung material properties must be set before Micromorphic ones.");}
    int offset = coeffs_.size();

    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(eta));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(nu));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(kappa));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(sigma));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau1));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau2));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau3));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau4));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau5));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau6));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau7));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau8));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau9));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau10));
    coeffs_.emplace_back(std::make_unique<mfem::ConstantCoefficient>(tau11));

    params_.insert({"eta", coeffs_[offset].get()});
    params_.insert({"nu", coeffs_[offset+1].get()});
    params_.insert({"kappa", coeffs_[offset+2].get()});
    params_.insert({"tau", coeffs_[offset+3].get()});
    params_.insert({"sigma", coeffs_[offset+4].get()});
    params_.insert({"tau1", coeffs_[offset+5].get()});
    params_.insert({"tau2", coeffs_[offset+6].get()});
    params_.insert({"tau3", coeffs_[offset+7].get()});
    params_.insert({"tau4", coeffs_[offset+8].get()});
    params_.insert({"tau5", coeffs_[offset+9].get()});
    params_.insert({"tau6", coeffs_[offset+10].get()});
    params_.insert({"tau7", coeffs_[offset+11].get()});
    params_.insert({"tau8", coeffs_[offset+12].get()});
    params_.insert({"tau9", coeffs_[offset+13].get()});
    params_.insert({"tau10", coeffs_[offset+14].get()});
    params_.insert({"tau11", coeffs_[offset+15].get()});
}

void MFM::SetEringenProps(mfem::Coefficient& eta, mfem::Coefficient& nu, mfem::Coefficient& kappa, 
                            mfem::Coefficient& tau, mfem::Coefficient& sigma, mfem::Coefficient& tau1, 
                            mfem::Coefficient& tau2, mfem::Coefficient& tau3, mfem::Coefficient& tau4, 
                            mfem::Coefficient& tau5, mfem::Coefficient& tau6, mfem::Coefficient& tau7, 
                            mfem::Coefficient& tau8, mfem::Coefficient& tau9, mfem::Coefficient& tau10, 
                            mfem::Coefficient& tau11)
{
    if (params_.empty()) {MFEM_ABORT("Fung material properties must be set before Micromorphic ones.");}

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
