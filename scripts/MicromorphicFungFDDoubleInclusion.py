import subprocess
import AuxFuncs as af
from DoubleInclusionMesh import InclusionRadius, InclusionSpacing, MeshFile

ResultDirectory = "../results/DoubleInclusion/"

E = 10.
nu = 0.
LengthScales = [InclusionRadius*i for i in range(1,7)]
a = 5.*E
Lambda = a*af.ComputeLambda(E, nu)
mu = a*af.ComputeMu(E, nu)
kappa = mu
u_r = -InclusionRadius/2.

def main():

    CommandLineInput = ["../build/MicromorphicFungFDDoubleInclusion"]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(a)]) 
    CommandLineInput.extend(["-A1", str(E)])
    CommandLineInput.extend(["-A2", str(E)])
    CommandLineInput.extend(["-A3", str(E/2.)])
    CommandLineInput.extend(["-A4", str(E/2.)])
    CommandLineInput.extend(["-A5", "0."])
    CommandLineInput.extend(["-A6", "0."])
    CommandLineInput.extend(["-eta", "0."])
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
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])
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
