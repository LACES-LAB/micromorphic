import AuxiliaryFunctions as af
from problems.MicromorphicFungUniaxialWithInclusion import ResultDir

affine_filename = "../../affine/results/SquareWithInclusion.vtk"

if af.CheckExistence(affine_filename):

    micromorphic_filename = str(ResultDir + "MicromorphicSquareWithInclusion.vtk")
    output_filename = str(ResultDir + "FieldDifference.vtk")
    field_names = ["sigma0", "sigma3"]
    af.ComputeFieldDifference(micromorphic_filename, affine_filename, output_filename, field_names)
