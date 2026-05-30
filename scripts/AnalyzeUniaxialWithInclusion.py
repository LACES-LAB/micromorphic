import AuxFuncs as af
from MicromorphicFungUniaxialWithInclusion import ResultDirectory

file1 = str(ResultDirectory + "MicromorphicSquareWithInclusion.vtk")
file2 = "../../TotalLagrangianIntegrators/results/SquareWithInclusion.vtk"
output_file = str(ResultDirectory + "FieldDifference.vtk")
field_names = ["sigma0", "sigma3"]
af.ComputeFieldDifference(file1, file2, output_file, field_names)
