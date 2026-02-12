import subprocess
import AuxFuncs as af
from math import sqrt

ResultDirectory = "../results/SizeEffects/"
MeshFile = "../meshes/Square_8.msh" # 8 corresponds to 2116 elements 
Executable = "../build/MicromorphicSizeEffectsFD"

E = 5.6e6
nu = 0.
SizeRatios = [sqrt(2.)**power for power in range(1, 21)]
LengthScales = [1./Ratio for Ratio in SizeRatios]
mu = af.ComputeMu(E, nu)
f_eq = 1e3
u_eq = 8.9e-5 # Determined from force run

def main():
 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", ""])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-eta", "0."])
    CommandLineInput.extend(["-nu", "0."])
    CommandLineInput.extend(["-kappa", str(mu)])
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
    CommandLineInput.extend(["-u", str(u_eq)])
    CommandLineInput.extend(["-f", str(f_eq)])
    
    # Equivalent force runs
    CommandLineInput.extend(["-b", "0"])
    processes = []
    for i in range(0, len(LengthScales)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[32] = str(mu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)
    
    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

    # Equivalent displacement runs
    CommandLineInput[46] = "1"
    processes = []
    for i in range(0, len(LengthScales)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(i+len(LengthScales)) + ".vtk")
        CommandLineInput[32] = str(mu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
