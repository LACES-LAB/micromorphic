#ifndef ENUMS_HPP
#define ENUMS_HPP

// This file contains all enums used accross the libraries in this code base

// Block of the matrix where the integrator has been assigned (linear formulation only)
enum class Block {TopLeft, TopRight, BottomLeft, BottomRight};

// Determines how the relative strain is constructed for the linear problem
enum class LinearFormulation {Mindlin, Eringen};

// Determines how the relative strain is constucted for the finite deformation problem
enum class NonlinearFormulation {Eringen, Physical};

// Describes how the boundary condition is defined
enum class BCType {Constant, Function, Point, Grid};

// Determines what material parameters are entered into the std::unordered_map
enum class MaterialDescription {AffineIsotropic, AffineFung, MicromorphicIsotropic, MicromorphicFung};

// Used to perscribe the configuration of the stress recovered
enum class StressConfiguration {PK2, PK1, Cauchy};

#endif