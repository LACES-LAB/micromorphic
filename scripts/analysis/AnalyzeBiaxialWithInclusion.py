import AuxiliaryFunctions as af
from problems.MicromorphicFungFDBiaxialExtension import ResultDir

affine_filename = "../../affine/results/BiaxialExtension/AffineBiaxialWithInclusion.vtk"

if af.CheckExistence(affine_filename):

    micromorphic_filename = str(ResultDir + "MicromorphicBiaxialWithInclusion.vtk")
    output_filename = str(ResultDir + "BiaxialInclusionFieldDifference.vtk")
    field_names = ["sigma" + str(i) for i in range(0,4)]
    af.ComputeFieldDifference(affine_filename, micromorphic_filename, output_filename, field_names)
