import AuxFuncs as af
from MicromorphicFungUniaxialWithInclusion import ResultDirectory
from pathlib import Path

filename2 = "../../affine/results/SquareWithInclusion.vtk"
affine_file_path = Path(filename2)

if affine_file_path.is_file():

    filename1 = str(ResultDirectory + "MicromorphicSquareWithInclusion.vtk")
    output_filename = str(ResultDirectory + "FieldDifference.vtk")
    field_names = ["sigma0", "sigma3"]
    af.ComputeFieldDifference(filename1, filename2, output_filename, field_names)
