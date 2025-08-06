import subprocess
import AuxFuncs as af
from math import sqrt
from time import sleep

ResultDirectory = "../results/SizeEffects/"
MeshFile = "../meshes/UnitSquare_8.msh" # 8 corresponds to 2116 elements 
Executable = "../build/MicromorphicUniaxialExtension"

E = 1e6
nu = 0.
BoundaryConditionType = [0, 1]
SizeRatios = [sqrt(2.)**power for power in range(0, 21)]
LengthScale = [1./Ratio for Ratio in SizeRatios]

mu = af.ComputeMu(E, nu)
Lambda = af.ComputeLambda(E, nu)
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
A10 = mu*LengthScale[0]**2
A11 = 0.
A13 = 0.
A14 = 0.
A15 = 0.

# Boundary condition values
EqModulus = af.ComputeEquivalentModulus(E, 46, lambda x : 1.+(x**2-x)/2.)
EqForce = 1e3
EqDisplacement = EqForce / EqModulus
BoundaryMicroDispGrad = EqForce / E # Material props approach E on boundary

def main():
 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--index", " "])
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
    CommandLineInput.extend(["--BoundaryConditionType", " "])
    CommandLineInput.extend(["--uBoundaryCondition", " "])
    CommandLineInput.extend(["--phiBoundaryCondition", str(BoundaryMicroDispGrad)])

    for ii in range(0, len(BoundaryConditionType)):
        for jj in range(0, len(LengthScale)):

            CommandLineInput[6] = str(jj)
            CommandLineInput[34] = str(mu*LengthScale[jj]**2)
            CommandLineInput[44] = str(BoundaryConditionType[ii])
            if ii == 0:
                CommandLineInput[46] = str(EqForce)
            elif ii == 1:
                CommandLineInput[46] = str(EqDisplacement)

            _ = subprocess.run(CommandLineInput) # Run MFEM code 
            sleep(4) # Delay to allow file system to write to disk
            
            print(f"[{int(100.*(ii*len(LengthScale) + jj + 1.) /
                    (len(BoundaryConditionType)*len(LengthScale)))}%] Complete")

if __name__ == "__main__":
    main()
    