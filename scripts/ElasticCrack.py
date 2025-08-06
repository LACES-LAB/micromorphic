import subprocess
import AuxFuncs as af
from CrackMesh import CrackTipMeshSize
from time import sleep

Executable = "../build/ElasticCrack"
ResultDirectory = "../results/Crack/"

E = 1e6
nu = 0.45

Force = 6e3 # Force boundary condition

def main():

    print("Running elastic crack cases... ")

    for ii in range(0, len(CrackTipMeshSize)):

        MeshFile = "../meshes/Crack_" + str(ii) + ".msh"
        CommandLineInput = [Executable]
        CommandLineInput.extend(["--MeshFile", MeshFile])
        CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
        CommandLineInput.extend(["--index", str(ii)])
        CommandLineInput.extend(["--mu", str(af.ComputeMu(E, nu))])
        CommandLineInput.extend(["--lambda", str(af.ComputeLambda(E, nu))])
        CommandLineInput.extend(["--TopForce", str(Force)])

        _ = subprocess.run(CommandLineInput) # Run MFEM code
        sleep(4) # Delay to allow file system to write to disk

        # Create tensor object from scalar component values for paraview
        Filename = ResultDirectory + "elastic_result_" + str(ii) + ".vtk"
        af.Create3DTensorFrom2DComponents(Filename, "sigma")

        print(f"[{int(100.*(ii + 1.) / len(CrackTipMeshSize))}%] Complete")

if __name__ == "__main__":
    main()
