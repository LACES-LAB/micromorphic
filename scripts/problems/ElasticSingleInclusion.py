import subprocess
from time import sleep
from meshes.SingleInclusionMesh import InclusionRadius
from problems.MicromorphicSingleInclusion import ResultDir, mu, Lambda, u_r
from AuxiliaryFunctions import BinaryDir, MeshDir

def main():

    # Create command line input 
    CommandLineInput = [str(BinaryDir + "ESI")]
    CommandLineInput.extend(["--MeshFile", str(MeshDir + "SingleInclusionFarField.msh")])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "elastic_result.vtk")])
    CommandLineInput.extend(["--lambda", str(Lambda)])
    CommandLineInput.extend(["--mu", str(mu)])
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])

    # Run MFEM Elasticity code
    _ = subprocess.run(CommandLineInput)
    sleep(4) # Delay to allow file system to write to disk 

if __name__ == "__main__":
    main()
