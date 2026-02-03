import subprocess
import AuxFuncs as af
from DoubleInclusionMesh import InclusionRadius, InclusionSpacing, MeshFile

Executable = "../build/MicromorphicDoubleInclusionFD"
ResultDirectory = "../results/DoubleInclusion/"
LengthScales = [InclusionRadius*i/5. for i in range(1,11)]
E = 5.6e6
nu = 0.4
mu = af.ComputeMu(E,nu)
Lambda = af.ComputeLambda(E,nu)

def main():

    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--index", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-eta", str(Lambda)])
    CommandLineInput.extend(["-nu", "0."])
    CommandLineInput.extend(["-kappa", str(mu)])
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", "0."])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", str(Lambda*LengthScales[0]**2)])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", str(mu*LengthScales[0]**2)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(-0.38*InclusionRadius)])
    CommandLineInput.extend(["--InclusionSpacing", str(InclusionSpacing)])

    processes = []
    for i in range(0,len(LengthScales)):
        CommandLineInput[6] = str(i)
        CommandLineInput[26] = str(Lambda*LengthScales[i]**2)
        CommandLineInput[34] = str(mu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
