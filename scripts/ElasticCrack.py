import subprocess
import AuxFuncs as af
from CrackMesh import CrackTipMeshSize
from MicromorphicCrack import ResultDirectory, mu, Lambda, Force
from time import sleep

def main():

    print("Running elastic crack cases... ")

    CommandLineInput = ["../build/ElasticCrack"]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["--mu", str(mu)])
    CommandLineInput.extend(["--lambda", str(Lambda)])
    CommandLineInput.extend(["--TopForce", str(Force)])

    for i in range(0, len(CrackTipMeshSize)):

        ResultFile = str(ResultDirectory + "elastic_result_" + str(i) + ".vtk")

        CommandLineInput[2] = str("../meshes/Crack_" + str(i) + ".msh")
        CommandLineInput[4] = ResultFile
        _ = subprocess.run(CommandLineInput) # Run MFEM code
        sleep(4) # Delay to allow file system to write to disk

        # Create tensor object from scalar component values for paraview
        af.Create3DTensorFrom2DComponents(ResultFile, "sigma")

        print(f"[{int(100.*(i + 1.) / len(CrackTipMeshSize))}%] Complete")

if __name__ == "__main__":
    main()
