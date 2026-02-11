import subprocess
import AuxFuncs as af
from time import sleep

Executable = "../build/MicromorphicSingleInclusion"
ResultDirectory = "../results/Sensitivities/"
MeshFile = "../meshes/SingleInclusionFarField.msh"

E = 1e6
nu = 0.45
InclusionRadius = 0.001
LengthScale = 0.27*InclusionRadius
ContractionPercent = 3. # Changed from 10. after LANL suggestion

Lambda = af.ComputeLambda(E, nu)
mu = af.ComputeMu(E, nu)
b1 = 0.
b2 = 2.*mu
b3 = 0.
g1 = 0.
g2 = 0.
A1 = 0.
A2 = 0.
A3 = 0.
A4 = 0.
A5 = 0.
A8 = 0.
A10 = mu*LengthScale**2
A11 = 0.
A13 = 0. 
A14 = 0.
A15 = 0.

def RunMFEM(CommandLineInput):
        result = subprocess.run(CommandLineInput, capture_output=False, text=True)
        sleep(8) # Delay to allow file system to write to disk
        if (int(result.returncode) == 0):
            # Create tensor objects from scalar component values for paraview
            #Filename = ResultDirectory + "micromorphic_result_" + str(CommandLineInput[6]) + ".vtk"
            #af.Create3DTensorFrom2DComponents(Filename, "phi")
            print(f"[{int(100.*(float(CommandLineInput[6])+1.)/19.)}%] \033[32mSolved\033[0m")
        else:
            print(f"[{int(100.*(float(CommandLineInput[6])+1.)/19.)}%] \033[31mFailed\033[0m")
    
def main():

    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--index", str(0)])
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
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(-InclusionRadius*ContractionPercent/100.)])

    RunMFEM(CommandLineInput)

    for ii in range(0,18):

        if ii <= 6:
            perturbation = E/10. # 10 % perturbation
        elif ii > 6:
            perturbation = (E*LengthScale**2)/10. # 10 % perturbation adjusted for length scale

        CommandLineInput[6] = str(ii + 1)
        CommandLineInput[8+2*ii] = str(float(CommandLineInput[8+2*ii]) + perturbation)
        RunMFEM(CommandLineInput)
        CommandLineInput[8+2*ii] = str(float(CommandLineInput[8+2*ii]) - perturbation)

if __name__ == "__main__":
    main()
