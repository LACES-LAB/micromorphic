import subprocess
import AuxiliaryFunctions as af
from meshes.CrackMesh import CrackTipMeshSize
from problems.MicromorphicCrack import ResultDir, mu, Lambda, Force
from time import sleep

def main():

    print("Running elastic crack cases... ")

    CommandLineInput = [str(af.BinaryDir + "EC")]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["--mu", str(mu)])
    CommandLineInput.extend(["--lambda", str(Lambda)])
    CommandLineInput.extend(["--TopForce", str(Force)])

    for i in range(0, len(CrackTipMeshSize)):

        ResultFile = str(ResultDir + "elastic_result_" + str(i) + ".vtk")

        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = ResultFile
        _ = subprocess.run(CommandLineInput) # Run MFEM code
        sleep(4) # Delay to allow file system to write to disk

        # Create tensor object from scalar component values for paraview
        af.Create3DTensorFrom2DComponents(ResultFile, "sigma")

        print(f"[{int(100.*(i + 1.) / len(CrackTipMeshSize))}%] Complete")

if __name__ == "__main__":
    main()
