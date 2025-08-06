import subprocess
import AuxFuncs as af

Executable = "../build/MicromorphicGreenFunction"
ResultDirectory = "../results/GreenFunction/"
MeshFile = "../meshes/GreenFunctionFarField3D.msh"

E = 1e6
Nu = 0.45
LengthScale = 2e-2
Force = 1e3

Mu = af.ComputeMu(E, Nu)
Lambda = af.ComputeLambda(E, Nu)
b_1 = 0.
b_2 = Mu
b_3 = 0.
g_1 = 0.
g_2 = 0.
A_1 = 0.
A_2 = 0.
A_3 = 0.
A_4 = 0.
A_5 = 0.
A_8 = 0.
A_10 = Mu*LengthScale**2
A_11 = 0.
A_13 = 0.
A_14 = 0.
A_15 = 0.

def main():
    
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["-Lambda", str(Lambda)])
    CommandLineInput.extend(["-Mu", str(Mu)])
    CommandLineInput.extend(["-b_1", str(b_1)])
    CommandLineInput.extend(["-b_2", str(b_2)])
    CommandLineInput.extend(["-b_3", str(b_3)])
    CommandLineInput.extend(["-g_1", str(g_1)])
    CommandLineInput.extend(["-g_2", str(g_2)])
    CommandLineInput.extend(["-A_1", str(A_1)])
    CommandLineInput.extend(["-A_2", str(A_2)])
    CommandLineInput.extend(["-A_3", str(A_3)])
    CommandLineInput.extend(["-A_4", str(A_4)])
    CommandLineInput.extend(["-A_5", str(A_5)])
    CommandLineInput.extend(["-A_8", str(A_8)])
    CommandLineInput.extend(["-A_10", str(A_10)])
    CommandLineInput.extend(["-A_11", str(A_11)])
    CommandLineInput.extend(["-A_13", str(A_13)])
    CommandLineInput.extend(["-A_14", str(A_14)])
    CommandLineInput.extend(["-A_15", str(A_15)])
    CommandLineInput.extend(["--Force", str(Force)])
    CommandLineInput.extend(["--SolverType", "1"]) 
 
    _ = subprocess.run(CommandLineInput) # Run MFEM code

    # Create tensor object from scalar component values for paraview
    #Filename = ResultDirectory + "micromorphic_3D_result_0.vtk"
    #af.Create3DTensorFrom2DComponents(Filename, "phi")

if __name__ == "__main__":
    main()
