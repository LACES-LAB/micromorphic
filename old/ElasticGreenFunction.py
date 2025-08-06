import subprocess
import AuxFuncs as af

Executable = "../build/ElasticGreenFunction"
ResultDirectory = "../results/GreenFunction/"
MeshFile = "../meshes/GreenFunctionFarField.msh"

E = 1.e6
nu = 0.45

# Force and displacement for center point (ONE MUST BE 0.)
Displacement = 0.
Force = 1e3

CommandLineInput = [Executable]
CommandLineInput.extend(["--MeshFile", MeshFile])
CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
CommandLineInput.extend(["-l", str(af.ComputeLambda(E, nu))])
CommandLineInput.extend(["-m", str(af.ComputeMu(E, nu))])
CommandLineInput.extend(["-d", str(Displacement)])
CommandLineInput.extend(["-f", str(Force)])

_ = subprocess.run(CommandLineInput) # Run MFEM code

# Create tensor object from scalar component values for paraview
Filename = ResultDirectory + "elastic_result.vtk"
af.Create3DTensorFrom2DComponents(Filename, "disp_grad")
