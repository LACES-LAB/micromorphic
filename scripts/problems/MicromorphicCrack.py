import subprocess
import AuxiliaryFunctions as af
from meshes.CrackMesh import CrackTipMeshSize
from time import sleep
 
ResultDir = af.ResultDir + "Crack/"

E = 1e6
nu = 0.45
LengthScale = 1e-4

mu = af.ComputeMu(E, nu)
Lambda = af.ComputeLambda(E, nu)
b1 = 4.*Lambda
b2 = 4.*mu
g1 = -Lambda
g2 = -mu
A10 = mu*LengthScale**2

Force = 6e3 # Force boundary condition
MicroDisplacementGradient = 0.006 # Micro displacement gradient boundary condition

def main():

    print("Running micromorphic crack cases... ")

    CommandLineInput = [af.BinaryDir + "MC"]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-b1", str(b1)])
    CommandLineInput.extend(["-b2", str(b2)])
    CommandLineInput.extend(["-b3", "0."])
    CommandLineInput.extend(["-g1", str(g1)])
    CommandLineInput.extend(["-g2", str(g2)])
    CommandLineInput.extend(["-A1", "0."])
    CommandLineInput.extend(["-A2", "0."])
    CommandLineInput.extend(["-A3", "0."])
    CommandLineInput.extend(["-A4", "0."])
    CommandLineInput.extend(["-A5", "0."])
    CommandLineInput.extend(["-A8", "0."])
    CommandLineInput.extend(["-A10", str(A10)])
    CommandLineInput.extend(["-A11", "0."])
    CommandLineInput.extend(["-A13", "0."])
    CommandLineInput.extend(["-A14", "0."])
    CommandLineInput.extend(["-A15", "0."])
    CommandLineInput.extend(["--TopForce", str(Force)])
    CommandLineInput.extend(["--BottomPhi", str(MicroDisplacementGradient)])

    for i in range(0, len(CrackTipMeshSize)):

        ResultFile = str(ResultDir + "micromorphic_result_" + str(i) + ".vtk")

        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = ResultFile
        _ = subprocess.run(CommandLineInput) # Run MFEM code 
        sleep(4) # Delay to allow file system to write to disk

        # Create tensor objects from scalar component values for paraview
        af.Create3DTensorFrom2DComponents(ResultFile, "phi")
        af.Create3DTensorFrom2DComponents(ResultFile, "sigma")

        print(f"[{int(100.*(i + 1.) / len(CrackTipMeshSize))}%] Complete")

if __name__ == "__main__":
    main()
