import subprocess
import AuxFuncs as af
from UnitSquareMesh import NumberOfElements

# General simulation parameters
ResultDirectory = "../Results/WeakBC/"
Executable = "../build/MicromorphicUniaxialExtensionWeakBC"

# Material properties
E = 1e6
Nu = 0.45
Mu = af.ComputeMu(E, Nu)
Lambda = af.ComputeLambda(E, Nu)
b1 = Mu
b2 = Lambda
c1 = 0.
c2 = 0.
LengthScale = 0.01
A1 = LengthScale**2 * Mu
A2 = LengthScale**2 * Lambda

# Boundary condition values
Force = 1e3

def main():

    # Create command line input 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", ""])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--II", " "])
    CommandLineInput.extend(["--JJ", "0"])
    CommandLineInput.extend(["--Lambda", str(Lambda)])
    CommandLineInput.extend(["--Mu", str(Mu)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-b1", str(b1)])
    CommandLineInput.extend(["-b2", str(b2)])
    CommandLineInput.extend(["-c1", str(c1)])
    CommandLineInput.extend(["-c2", str(c2)])
    CommandLineInput.extend(["--BoundaryConditionType", "0"])
    CommandLineInput.extend(["--uBoundaryCondition", str(Force)])

    for ii in range(0, len(NumberOfElements)):
        
        # Update command line
        CommandLineInput[2] = "../Meshes/UnitSquare_" + str(ii) + ".msh"
        CommandLineInput[6] = str(ii)

        # Run MFEM code 
        _ = subprocess.run(CommandLineInput)
        if ii == 0 or ii == 10:
            af.Create3DTensorFrom2DComponents(ResultDirectory + "micromorphic_weak_bc_result_" + 
                                              str(ii) + ".vtk", "phi")
        print(f"[{int(100.*(ii + 1.)/len(NumberOfElements))}%] Complete")

if __name__ == "__main__":
    main()
    