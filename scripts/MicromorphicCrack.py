import subprocess
import AuxFuncs as af
from CrackMesh import CrackTipMeshSize
from time import sleep

Executable = "../build/MicromorphicCrack"
ResultDirectory = "../results/Crack/"

E = 1e6
nu = 0.45
LengthScale = 1e-5

mu = af.ComputeMu(E, nu)
Lambda = af.ComputeLambda(E, nu)
b1 = 4.*Lambda
b2 = 4.*mu
b3 = 0.
g1 = -Lambda
g2 = -mu
A1 = 0.
A2 = 0.
A3 = Lambda*LengthScale**2
A4 = 0.
A5 = 0.
A8 = 0.
A10 = mu*LengthScale**2
A11 = 0.
A13 = 0.
A14 = 0.
A15 = 0.

Force = 6e3 # Force boundary condition
MicroDisplacementGradient = 0.006 # Micro displacement gradient boundary condition

def main():

    print("Running micromorphic crack cases... ")

    for ii in range(0, len(CrackTipMeshSize)):

        MeshFile = "../meshes/Crack_" + str(ii) + ".msh"
        CommandLineInput = [Executable]
        CommandLineInput.extend(["--MeshFile", MeshFile])
        CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
        CommandLineInput.extend(["--index", str(ii)])
        CommandLineInput.extend(["-lambda", str(Lambda)])
        CommandLineInput.extend(["-mu", str(mu)])
        CommandLineInput.extend(["-b1", str(b1)])
        CommandLineInput.extend(["-b2", str(b2)])
        CommandLineInput.extend(["-b3", str(b3)])
        CommandLineInput.extend(["-g1", str(g1)])
        CommandLineInput.extend(["-g2", str(g2)])
        CommandLineInput.extend(["-A1", str(A1)])
        CommandLineInput.extend(["-A2", str(A2)])
        CommandLineInput.extend(["-A3", str(A3)])
        CommandLineInput.extend(["-A4", str(A4)])
        CommandLineInput.extend(["-A5", str(A5)])
        CommandLineInput.extend(["-A8", str(A8)])
        CommandLineInput.extend(["-A10", str(A10)])
        CommandLineInput.extend(["-A11", str(A11)])
        CommandLineInput.extend(["-A13", str(A13)])
        CommandLineInput.extend(["-A14", str(A14)])
        CommandLineInput.extend(["-A15", str(A15)])
        CommandLineInput.extend(["--TopForce", str(Force)])
        CommandLineInput.extend(["--BottomPhi", str(MicroDisplacementGradient)])

        _ = subprocess.run(CommandLineInput) # Run MFEM code 
        sleep(4) # Delay to allow file system to write to disk

        # Create tensor objects from scalar component values for paraview
        Filename = ResultDirectory + "micromorphic_result_" + str(ii) + ".vtk"
        af.Create3DTensorFrom2DComponents(Filename, "phi")
        af.Create3DTensorFrom2DComponents(Filename, "sigma")

        print(f"[{int(100.*(ii + 1.) / len(CrackTipMeshSize))}%] Complete")

if __name__ == "__main__":
    main()
