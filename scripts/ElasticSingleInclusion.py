import subprocess
from time import sleep
from SingleInclusionMesh import InclusionRadius
from MicromorphicSingleInclusion import ResultDirectory, mu, Lambda, u_r

def main():

    # Create command line input 
    CommandLineInput = ["../build/ElasticSingleInclusion"]
    CommandLineInput.extend(["--MeshFile", "../meshes/SingleInclusionFarField.msh"])
    CommandLineInput.extend(["--ResultFile", str(ResultDirectory + "elastic_result.vtk")])
    CommandLineInput.extend(["--lambda", str(Lambda)])
    CommandLineInput.extend(["--mu", str(mu)])
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])

    # Run MFEM Elasticity code
    _ = subprocess.run(CommandLineInput)
    sleep(4) # Delay to allow file system to write to disk 

if __name__ == "__main__":
    main()
