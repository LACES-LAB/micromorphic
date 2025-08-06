import subprocess
import AuxFuncs as af
from time import sleep

Executable = "../build/ElasticSingleInclusion"
ResultDirectory = "../results/SingleInclusion/"
MeshFile = "../meshes/SingleInclusionFarField.msh"

# Material parameters
E = 1e6
nu = 0.45

# Simluation specific parameters
InclusionRadius = 0.001
RadialDisplacement = -InclusionRadius * 10./100.
RadialForce = 0.

# Create command line input 
CommandLineInput = [Executable]
CommandLineInput.extend(["--MeshFile", MeshFile])
CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
CommandLineInput.extend(["--lambda", str(af.ComputeLambda(E, nu))])
CommandLineInput.extend(["--mu", str(af.ComputeMu(E, nu))])
CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
CommandLineInput.extend(["--RadialDisplacement", str(RadialDisplacement)])

# Run MFEM Elasticity code
_ = subprocess.run(CommandLineInput)
sleep(4) # Delay to allow file system to write to disk 

Filename = ResultDirectory + "elastic_result.vtk"
af.Create3DTensorFrom2DComponents(Filename, "disp_grad")
