import subprocess
import AuxFuncs as af

# Executable file location and directory to save results
Executable = "../build/ElasticSingleInclusion"
ResultDirectory = "../Results/SingleInclusion/"
MeshFile = "../Meshes/SingleInclusionFarField.msh"

# Independent Material Properties
E = 1.e6
nu = 0.45

# Simluation specific parameters
InclusionRadius = 0.001
RadialDisplacement = -InclusionRadius * 10./100.
RadialForce = 0.

# Create command line input 
CommandLineInput = [Executable]
CommandLineInput.extend(["--MeshFile", MeshFile])
CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
CommandLineInput.extend(["-l", str(af.ComputeLambda(E, nu))])
CommandLineInput.extend(["-m", str(af.ComputeMu(E, nu))])
CommandLineInput.extend(["-ri", str(InclusionRadius)])
CommandLineInput.extend(["-d", str(RadialDisplacement)])
CommandLineInput.extend(["-f", str(RadialForce)])

# Run MFEM Elasticity code
_ = subprocess.run(CommandLineInput)

Filename = ResultDirectory + "elastic_result.vtk"
af.Create3DTensorFrom2DComponents(Filename, "disp_grad")
