import subprocess
import AuxFuncs as af

# Executable, results, and mesh locations
Executable = "../build/ElasticUniaxialExtension"
ResultDirectory = "../Results/SizeEffects/"
MeshFile = "../Meshes/UnitSquare.msh"

# Material properties
E = 1e6
nu = 0.1

# Boundary condition information
Force = 1e3
BoundaryConditionType = [0, 1]

# Create command line input 
CommandLineInput = [Executable]
CommandLineInput.extend(["--MeshFile", MeshFile])
CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
CommandLineInput.extend(["--Lambda", str(af.ComputeLambda(E, nu))])
CommandLineInput.extend(["--Mu", str(af.ComputeMu(E, nu))])
CommandLineInput.extend(["--BoundaryConditionType", " "])
CommandLineInput.extend(["--Force", str(Force)])

for ii in range(0, len(BoundaryConditionType)):

    # Update command line and run MFEM elasticity code
    CommandLineInput[10] = str(BoundaryConditionType[ii])
    _ = subprocess.run(CommandLineInput)
    print(f"[{int(100.*(ii+1.)/len(BoundaryConditionType))}%] Complete")
