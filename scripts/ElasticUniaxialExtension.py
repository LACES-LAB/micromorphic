import subprocess
from MicromorphicUniaxialExtension import ResultDirectory, mu, Lambda, displacement, force

def main():

    # Command line input for displacement boundary condition run
    CommandLineInput = ["../build/ElasticUniaxialExtension"]
    CommandLineInput.extend(["--MeshFile", "../meshes/Square_8.msh"]) # 8 corresponds to 2116 elements 
    CommandLineInput.extend(["--ResultFile", str(ResultDirectory + "elastic_result_0.vtk")])
    CommandLineInput.extend(["--lambda", str(Lambda)])
    CommandLineInput.extend(["--mu", str(mu)])
    CommandLineInput.extend(["-b", "0"])
    CommandLineInput.extend(["-u", str(displacement)])
    CommandLineInput.extend(["-f", str(force)])
    _ = subprocess.run(CommandLineInput)

    # Update command line input for force boundary condition run
    CommandLineInput[4] = str(ResultDirectory + "elastic_result_1.vtk")
    CommandLineInput[10] = "1"
    _ = subprocess.run(CommandLineInput)


if __name__ == "__main__":
    main()
