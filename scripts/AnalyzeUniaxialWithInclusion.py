import AuxFuncs as af
from MicromorphicFungUniaxialWithInclusion import ResultDirectory

affine_filename = "../../affine/results/SquareWithInclusion.vtk"

if af.CheckExistence(affine_filename):

    micromorphic_filename = str(ResultDirectory + "MicromorphicSquareWithInclusion.vtk")
    output_filename = str(ResultDirectory + "FieldDifference.vtk")
    field_names = ["sigma0", "sigma3"]
    af.ComputeFieldDifference(micromorphic_filename, affine_filename, output_filename, field_names)
