import subprocess
import AuxFuncs as af
#import RandomFieldGenerator as rfg
from math import sqrt

ResultDirectory = "../Results/SizeEffects/"
MeshFile = "../Meshes/UnitSquare_8.msh" # 8 corresponds to 2116 elements 
Executable = "../build/MicromorphicUniaxialExtension"

E = 1e6
Nu = 0.
BoundaryConditionType = [0, 1]
SizeRatios = [sqrt(2.)**power for power in range(0, 21)]
LengthScale = [1./Ratio for Ratio in SizeRatios]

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
A_10 = Mu*LengthScale[0]**2
A_11 = 0.
A_13 = 0.
A_14 = 0.
A_15 = 0.

# Boundary condition values
EqModulus = af.ComputeEquivalentModulus(E, 46, lambda x : 1.+(x**2-x)/2.)
EqForce = 1e3
EqDisplacement = EqForce / EqModulus
BoundaryMicroDispGrad = EqForce / E # Material props approach E on boundary

def main():
 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--II", " "])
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
    CommandLineInput.extend(["--BoundaryConditionType", " "])
    CommandLineInput.extend(["--uBoundaryCondition", " "])
    CommandLineInput.extend(["--phiBoundaryCondition", str(BoundaryMicroDispGrad)])

    #rfg.GenerateRandom2DSquareField(1., 100, LengthScale[2], 2.)

    for ii in range(0, len(BoundaryConditionType)):
        for jj in range(0, len(LengthScale)):

            CommandLineInput[6] = str(jj)
            CommandLineInput[34] = str(Mu*LengthScale[jj]**2)
            CommandLineInput[44] = str(BoundaryConditionType[ii])
            if ii == 0:
                CommandLineInput[46] = str(EqForce)
            elif ii == 1:
                CommandLineInput[46] = str(EqDisplacement)

            _ = subprocess.run(CommandLineInput) # Run MFEM code 
            
            print(f"[{int(100.*(ii*len(LengthScale) + jj + 1.) /
                    (len(BoundaryConditionType)*len(LengthScale)))}%] Complete")

if __name__ == "__main__":
    main()
    