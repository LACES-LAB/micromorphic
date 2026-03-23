import subprocess
import AuxFuncs as af
from DoubleInclusionMesh import InclusionRadius, InclusionSpacing, MeshFile

ResultDirectory = "../results/DoubleInclusion/"

E = 20.
nu = 0.4
LengthScales = [InclusionRadius*i/5. for i in range(1,11)]
mu = af.ComputeMu(E,nu)
Lambda = af.ComputeLambda(E,nu)
kappa = mu

def main():

    CommandLineInput = ["../build/MicromorphicFungFDDoubleInclusion"]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", "1."])
    CommandLineInput.extend(["-A1", str(Lambda + 2.*mu)])
    CommandLineInput.extend(["-A2", str(Lambda + 2.*mu)])
    CommandLineInput.extend(["-A3", str(Lambda)])
    CommandLineInput.extend(["-A4", str(2.*mu)])
    CommandLineInput.extend(["-A5", "0."])
    CommandLineInput.extend(["-A6", "0."])
    CommandLineInput.extend(["-eta", str(Lambda)])
    CommandLineInput.extend(["-nu", "0."])
    CommandLineInput.extend(["-kappa", str(kappa)])
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", "0."])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", "0."])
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
        CommandLineInput[4] = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[42] = str(mu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
