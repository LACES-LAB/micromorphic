import subprocess
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius, MeshFile1
from time import sleep

Executable = "../build/MicromorphicSingleInclusion"
ResultDirectory = "../results/SingleInclusion/"

# Metadata
CommandLineIndices = [26, 28, 32] # Indices fo A3 A4 and A8
LengthScaleIndices = [0, 3, 5] # Selective indices for displacement plots
lFactors = [0.1, 0.14, 0.19, 0.27, 0.37, 0.52, 0.72, 1., 1.39, 1.93, 2.68, 3.73, 5.18, 7.2, 10.] # Log spaced
bFactors = [0.05] + [(ii/4.+0.25) for ii in range(0,20)]
gFactors = [(ii/10.-0.9) for ii in range(0,19)]

# Changed from 10. after LANL suggestion
ContractionPercent = 3. 

# Material parameters
E = 1e6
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
    result = subprocess.run(CommandLineInput, capture_output=False, text=True)
    sleep(8) # Delay to allow file system to write to disk
    if (result.returncode == 0):
        #Filename = ResultDirectory + "micromorphic_result_" + str(CommandLineInput[6]) + ".vtk"
        #af.Create3DTensorFrom2DComponents(Filename, "phi")
        print(f"[{int(100.*(float(CommandLineInput[6]) + 1.) / (len(LengthScaleIndices)*(len(g2)+len(b2)) + \
                    (len(CommandLineIndices)+1.)*len(LengthScales)))}%] \033[32mSolved\033[0m")
    else:
        print(f"[{int(100.*(float(CommandLineInput[6]) + 1.) / (len(LengthScaleIndices)*(len(g2)+len(b2)) + \
                    (len(CommandLineIndices)+1.)*len(LengthScales)))}%] \033[31mFailed\033[0m")

def main():

    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile1])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--index", " "])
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
    CommandLineInput.extend(["--RadialDisplacement", str(-InclusionRadius*ContractionPercent/100.)])

    for ii in range(0, len(g2)):
        for jj in range(0, len(LengthScaleIndices)): # Only 3 length scales

            CommandLineInput[6] = str(len(LengthScaleIndices)*ii + jj)
            CommandLineInput[18] = str(g1[ii])
            CommandLineInput[20] = str(g2[ii])
            CommandLineInput[26] = str(A3[LengthScaleIndices[jj]])
            CommandLineInput[34] = str(A10[LengthScaleIndices[jj]])
            RunMFEM(CommandLineInput)

    CommandLineInput[18] = "0." # Reset g1
    CommandLineInput[20] = "0." # Reset g2

    for ii in range(0, len(b2)):
        for jj in range(0, len(LengthScaleIndices)): # Only 3 length scales
            
            CommandLineInput[6] = str(len(LengthScaleIndices)*(len(g2)+ii) + jj)
            CommandLineInput[12] = str(b1[ii])
            CommandLineInput[14] = str(b2[ii])
            CommandLineInput[26] = str(A3[LengthScaleIndices[jj]])
            CommandLineInput[34] = str(A10[LengthScaleIndices[jj]])
            RunMFEM(CommandLineInput)

    CommandLineInput[12] = str(Lambda) # Reset b1
    CommandLineInput[14] = str(2.*mu) # Reset b2
    CommandLineInput[26] = "0." # Reset A3
    CommandLineInput[34] = "0." # Reset A10

    for ii in range(0, len(CommandLineIndices)+1): # +1 added for case with no lambda-like material parameter
        for jj in range(0, len(LengthScales)):

            CommandLineInput[6] = str(len(LengthScaleIndices)*(len(g2)+len(b2)) + len(LengthScales)*ii + jj)
            CommandLineInput[34] = str(A10[jj])
            if ii != len(CommandLineIndices):
                CommandLineInput[CommandLineIndices[ii]] = str(A3[jj])
                RunMFEM(CommandLineInput)
                CommandLineInput[CommandLineIndices[ii]] = "0."
            else:
                RunMFEM(CommandLineInput)

if __name__ == "__main__":
    main()
