import subprocess
import AuxFuncs as af
from time import sleep

Executable = "../build/ElasticUniaxialExtension"
ResultDirectory = "../results/SizeEffects/"
MeshFile = "../meshes/UnitSquare_8.msh" # 8 corresponds to 2116 elements 

# Material properties
E = 1e6
nu = 0.

# Boundary condition information
Force = 1e3
BoundaryConditionType = [0, 1]

# Create command line input 
CommandLineInput = [Executable]
CommandLineInput.extend(["--MeshFile", MeshFile])
CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
CommandLineInput.extend(["--lambda", str(af.ComputeLambda(E, nu))])
CommandLineInput.extend(["--mu", str(af.ComputeMu(E, nu))])
CommandLineInput.extend(["--BoundaryConditionType", " "])
CommandLineInput.extend(["--Force", str(Force)])

for ii in range(0, len(BoundaryConditionType)):

    # Update command line and run MFEM elasticity code
    CommandLineInput[10] = str(BoundaryConditionType[ii])
    _ = subprocess.run(CommandLineInput)
    sleep(4) # Delay to allow file system to write to disk
    print(f"[{int(100.*(ii+1.)/len(BoundaryConditionType))}%] Complete")
