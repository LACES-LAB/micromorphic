#include "mfem.hpp"
#include <cmath>
#include <iostream>

// This file contains a function to assess if a set of micromorphic material
// properties results in a positive definite strain energy function.

void CheckMicromorphicMatProps(double Lambda, double Mu, double b_1, double b_2, double b_3,
                                double g_1, double g_2, double A_1, double A_2, double A_3,
                                double A_4, double A_5, double A_8, double A_10, double A_11,
                                double A_13, double A_14, double A_15)
{
    int violations = 0;

    if ((3.*Lambda + 2.*Mu) < 0.) {violations++;}
    
    if (Mu < 0.) {violations++;}
    
    if (b_2 < b_3) {violations++;}
    
    if ((b_2 + b_3) < 0.) {violations++;}
    
    if ((b_2 + b_3 + 3.*b_1) < 0.) {violations++;}
    
    if (((b_2 + b_3)*Mu) < (2.*std::pow(g_2, 2))) {violations++;}

    double term1 = (3.*b_1 + b_2 + b_3)*(3.*Lambda + 2.*Mu);
    if ((term1 < std::pow((3.*g_1 + 2.*g_2), 2))) {violations++;}
    
    if ((A_10 + 2.*A_11) < std::abs(A_15 + A_13 + A_14)) {violations++;}
    
    double term2 = std::pow((A_15 - A_13), 2);
    term2 += std::pow((A_13 - A_14), 2);
    term2 += std::pow((A_14 - A_15), 2);
    if ((A_10 - A_11) < std::sqrt(term2/2.)) {violations++;}

    double alpha = A_5 + A_1 + 3.*A_4 + A_10 + A_13;
    double beta = 3.*A_5 + A_8 + A_2 + A_11 + A_14;
    double gamma = 3.*A_1 + A_2 + A_3 + A_11 + A_15;
    double zeta = 3.*A_5 + A_1 + A_4 + A_11 + A_14;
    double eta = A_5 + 3.*A_8 + A_2 + A_10 + A_15;
    double theta = A_1 + 3.*A_2 + A_3 + A_11 + A_13;
    double xi = A_5 + 3.*A_1 + A_4 + A_11 + A_15;
    double chi = A_5 + A_8 + 3.*A_2 + A_11 + A_13;
    double psi = A_1 + A_2 + 3.*A_3 + A_10 + A_14;

    double Trace_T = alpha + eta + psi;
    if (Trace_T < 0.) {violations++;}
    
    double Trace_Cofac_T = (eta*psi - theta*chi + alpha*psi - gamma*xi + alpha*eta - beta*zeta);
    if (Trace_Cofac_T < 0.) {violations++;}

    double det = alpha*eta*psi;
    det += beta*theta*xi;
    det += gamma*zeta*chi;
    det -= alpha*theta*chi;
    det -= beta*zeta*psi;
    det -= gamma*eta*xi;
    if (det < 0.) {violations++;}

    if (violations > 0) 
    {
        std::cout << violations << " inequalities are not satisfied for the strain";
        std::cout << " energy function to be positive definite.\n";
    }
}
