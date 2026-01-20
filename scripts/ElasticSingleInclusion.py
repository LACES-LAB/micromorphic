import subprocess
import AuxFuncs as af
from time import sleep

Executable = "../build/ElasticSingleInclusion"
ResultDirectory = "../results/FiniteDeformation/"
MeshFile = "../meshes/CoarseSingleInclusionFarField.msh"

# Material parameters
E = 5.6e6
nu = 0.4

# Simluation specific parameters
InclusionRadius = 0.001
RadialDisplacement = -(InclusionRadius*(32./100.))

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

Filename = ResultDirectory + "single_inclusion_elastic_result.vtk"
af.Create3DTensorFrom2DComponents(Filename, "disp_grad")
