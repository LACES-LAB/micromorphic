import AuxiliaryFunctions as af
from problems.BiaxialWithInclusion import ResultDir

affine_filename = ResultDir + "affine_biaxial_with_inclusion.vtk"

if af.CheckExistence(affine_filename):

    micromorphic_filename = str(ResultDir + "micromorphic_biaxial_with_inclusion.vtk")
    output_filename = str(ResultDir + "biaxial_with_inclusion_field_difference.vtk")
    field_names = ["sigma" + str(i) for i in range(0,4)]
    af.ComputeFieldDifference(affine_filename, micromorphic_filename, output_filename, field_names)
