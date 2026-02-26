import subprocess
import AuxFuncs as af
from math import sqrt

ResultDirectory = "../results/SizeEffects/"
MeshFile = "../meshes/Square_8.msh" # 8 corresponds to 2116 elements 
Executable = "../build/MicromorphicSizeEffectsFD"

E = 1e6
nu = 0.
SizeRatios = [sqrt(2.)**power for power in range(1, 19)]
LengthScales = [1./Ratio for Ratio in SizeRatios]
mu = af.ComputeMu(E, nu)

# Essential boundary condition values
u_eq = 0.001
phi_eq = 0.

# Traction boundary conditions recovered from essential case
T_eq = 2.016e3
#D_eq = [226.195, 212.073, 189.525, 158.608, 123.668, 91.111, 64.812, 
#        45.133, 30.902, 20.789, 13.699, 8.801, 5.481, 3.292, 1.899, 
#        1.052, 0.563, 0.293, 0.150, 0.076]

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
    CommandLineInput.extend(["-sigma", str(-mu/4.)])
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
    CommandLineInput.extend(["-phi", str(phi_eq)])
    CommandLineInput.extend(["-b", "1"])
    
    processes = []
    for i in range(0, len(LengthScales)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[32] = str(mu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)
    
    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

    # Update command line input
    CommandLineInput[41:43] = ["-T", str(T_eq)]
    CommandLineInput[43:45] = ["-D", str(0.)]
    CommandLineInput[46] = "0"

    processes = []
    for i in range(0, len(LengthScales)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(i+len(LengthScales)) + ".vtk")
        CommandLineInput[32] = str(mu*LengthScales[i]**2)
        #CommandLineInput[44] = str(D_eq[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
