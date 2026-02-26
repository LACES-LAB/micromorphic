#ifndef TESTMATERIALPROPERTIES_HPP
#define TESTMATERIALPROPERTIES_HPP

#include "mfem.hpp"

// Material properties for both formulations below are positive definite

// Lame-type elasticity parameters
auto lambda = mfem::ConstantCoefficient(100.);
auto mu = mfem::ConstantCoefficient(200.);

// Mindlin-specific micromorphic material properties 
auto b1 = mfem::ConstantCoefficient(90.);
auto b2 = mfem::ConstantCoefficient(150.);
auto b3 = mfem::ConstantCoefficient(120.);
auto g1 = mfem::ConstantCoefficient(40.);
auto g2 = mfem::ConstantCoefficient(80.);
auto A1 = mfem::ConstantCoefficient(3.);
auto A2 = mfem::ConstantCoefficient(4.);
auto A3 = mfem::ConstantCoefficient(9.);
auto A4 = mfem::ConstantCoefficient(8.);
auto A5 = mfem::ConstantCoefficient(5.);
auto A8 = mfem::ConstantCoefficient(7.);
auto A10 = mfem::ConstantCoefficient(20.);
auto A11 = mfem::ConstantCoefficient(13.);
auto A13 = mfem::ConstantCoefficient(12.);
auto A14 = mfem::ConstantCoefficient(15.);
auto A15 = mfem::ConstantCoefficient(11.);

// Eringen-specific micromorphic material properties 
auto eta = mfem::ConstantCoefficient(90.);
auto nu = mfem::ConstantCoefficient(120.);
auto kappa = mfem::ConstantCoefficient(150.);
auto tau = mfem::ConstantCoefficient(40.);
auto sigma = mfem::ConstantCoefficient(80.);
auto tau1 = mfem::ConstantCoefficient(3.);
auto tau2 = mfem::ConstantCoefficient(4.);
auto tau3 = mfem::ConstantCoefficient(9.);
auto tau4 = mfem::ConstantCoefficient(8.);
auto tau5 = mfem::ConstantCoefficient(5.);
auto tau6 = mfem::ConstantCoefficient(7.);
auto tau7 = mfem::ConstantCoefficient(20.);
auto tau8 = mfem::ConstantCoefficient(13.);
auto tau9 = mfem::ConstantCoefficient(12.);
auto tau10 = mfem::ConstantCoefficient(15.);
auto tau11 = mfem::ConstantCoefficient(11.);

// Fung anisotropic elasticity parameters
auto a = mfem::ConstantCoefficient(1.);
auto A1f = mfem::ConstantCoefficient(210.);
auto A2f = mfem::ConstantCoefficient(170.);
auto A3f = mfem::ConstantCoefficient(90.);
auto A4f = mfem::ConstantCoefficient(260.);
auto A5f = mfem::ConstantCoefficient(75.);
auto A6f = mfem::ConstantCoefficient(65.);

#endif
