import subprocess
import AuxFuncs as af
from CrackMesh import CrackTipMeshSize

Executable = "../build/ElasticCrack"
ResultDirectory = "../Results/Crack/"

E = 1e6
Nu = 0.45

Force = 6e3 # Force boundary condition

def main():

    print("Running elastic crack cases... ")

    for ii in range(0, len(CrackTipMeshSize)):

        MeshFile = "../Meshes/Crack_" + str(ii) + ".msh"
        CommandLineInput = [Executable]
        CommandLineInput.extend(["--MeshFile", MeshFile])
        CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
        CommandLineInput.extend(["--Mu", str(af.ComputeMu(E, Nu))])
        CommandLineInput.extend(["--Lambda", str(af.ComputeLambda(E, Nu))])
        CommandLineInput.extend(["--uBC", str(Force)])
        CommandLineInput.extend(["--II", str(ii)])

        _ = subprocess.run(CommandLineInput) # Run MFEM code 

        # Create tensor object from scalar component values for paraview
        Filename = ResultDirectory + "elastic_result_" + str(ii) + ".vtk"
        af.Create3DTensorFrom2DComponents(Filename, "sigma")

        print(f"[{int(100.*(ii + 1.) / len(CrackTipMeshSize))}%] Complete")

if __name__ == "__main__":
    main()
