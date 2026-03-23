import subprocess
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius, MeshFile1

ResultDirectory = "../results/SingleInclusion/"

# Inclusion contraction
u_r = -(InclusionRadius*(3./100.))

# Metadata
CommandLineIndices = [26, 28, 32] # Indices fo A3 A4 and A8
LengthScaleIndices = [0, 3, 5] # Selective indices for displacement plots
lFactors = [0.1, 0.14, 0.19, 0.27, 0.37, 0.52, 0.72, 1., 1.39, 1.93, 2.68, 3.73, 5.18, 7.2, 10.] # Log spaced
bFactors = [0.05] + [(i/4.+0.25) for i in range(0,20)]
gFactors = [(i/10.-0.9) for i in range(0,19)]

# Material parameters
E = 5.6e6
nu = 0.45
mu = af.ComputeMu(E, nu)
Lambda = af.ComputeLambda(E, nu)
b1 = [Lambda*Factor for Factor in bFactors]
b2 = [2.*mu*Factor for Factor in bFactors]
g1 = [Lambda*Factor for Factor in gFactors]
g2 = [mu*Factor for Factor in gFactors]
LengthScales = [InclusionRadius*Factor for Factor in lFactors]
A3 = [Lambda*LengthScale**2 for LengthScale in LengthScales]
A10 = [mu*LengthScale**2 for LengthScale in LengthScales]

def RunMFEM(CommandLineInput):
    result = subprocess.run(CommandLineInput)
    if (result.returncode == 0):
        print(f"[{int(100.*(float(CommandLineInput[6])+1.) / (len(LengthScaleIndices)*(len(g2)+len(b2)) + \
                    (len(CommandLineIndices)+1.)*len(LengthScales)))}%] \033[32mSolved\033[0m")
    else:
        print(f"[{int(100.*(float(CommandLineInput[6])+1.) / (len(LengthScaleIndices)*(len(g2)+len(b2)) + \
                    (len(CommandLineIndices)+1.)*len(LengthScales)))}%] \033[31mFailed\033[0m")

def main():

    CommandLineInput = ["../build/MicromorphicSingleInclusion"]
    CommandLineInput.extend(["--MeshFile", MeshFile1])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-b1", str(b1[4])])
    CommandLineInput.extend(["-b2", str(b2[4])])
    CommandLineInput.extend(["-b3", "0."])
    CommandLineInput.extend(["-g1", str(g1[9])])
    CommandLineInput.extend(["-g2", str(g2[9])])
    CommandLineInput.extend(["-A1", "0."])
    CommandLineInput.extend(["-A2", "0."])
    CommandLineInput.extend(["-A3", str(A3[LengthScaleIndices[0]])])
    CommandLineInput.extend(["-A4", "0."])
    CommandLineInput.extend(["-A5", "0."])
    CommandLineInput.extend(["-A8", "0."])
    CommandLineInput.extend(["-A10", str(A10[LengthScaleIndices[0]])])
    CommandLineInput.extend(["-A11", "0."])
    CommandLineInput.extend(["-A13", "0."])
    CommandLineInput.extend(["-A14", "0."])
    CommandLineInput.extend(["-A15", "0."])
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])


    for i in range(0, len(g2)):
        for j in range(0, len(LengthScaleIndices)): # Only 3 length scales
            idx = len(LengthScaleIndices)*i + j
            CommandLineInput[4] = str(ResultDirectory + "micromorphic_result_" + str(idx) + ".vtk")
            CommandLineInput[16] = str(g1[i])
            CommandLineInput[18] = str(g2[i])
            CommandLineInput[24] = str(A3[LengthScaleIndices[j]])
            CommandLineInput[32] = str(A10[LengthScaleIndices[j]])
            RunMFEM(CommandLineInput)

    CommandLineInput[16] = "0." # Reset g1
    CommandLineInput[18] = "0." # Reset g2

    for i in range(0, len(b2)):
        for j in range(0, len(LengthScaleIndices)): # Only 3 length scales
            idx = len(LengthScaleIndices)*(len(g2)+i) + j
            CommandLineInput[4] = str(ResultDirectory + "micromorphic_result_" + str(idx) + ".vtk")
            CommandLineInput[10] = str(b1[i])
            CommandLineInput[12] = str(b2[i])
            CommandLineInput[24] = str(A3[LengthScaleIndices[j]])
            CommandLineInput[32] = str(A10[LengthScaleIndices[j]])
            RunMFEM(CommandLineInput)

    CommandLineInput[10] = str(Lambda) # Reset b1
    CommandLineInput[12] = str(2.*mu) # Reset b2
    CommandLineInput[24] = "0." # Reset A3
    CommandLineInput[32] = "0." # Reset A10

    for i in range(0, len(CommandLineIndices)+1): # +1 added for case with no lambda-like material parameter
        for j in range(0, len(LengthScales)):
            idx = len(LengthScaleIndices)*(len(g2)+len(b2)) + len(LengthScales)*i + j
            CommandLineInput[4] = str(ResultDirectory + "micromorphic_result_" + str(idx) + ".vtk")
            CommandLineInput[32] = str(A10[j])
            if i != len(CommandLineIndices):
                CommandLineInput[CommandLineIndices[i]] = str(A3[j])
                RunMFEM(CommandLineInput)
                CommandLineInput[CommandLineIndices[i]] = "0."
            else:
                RunMFEM(CommandLineInput)

if __name__ == "__main__":
    main()
