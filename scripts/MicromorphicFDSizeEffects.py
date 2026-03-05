import subprocess
import AuxFuncs as af
from math import sqrt

Executable = "../build/MicromorphicFDSizeEffects"
MeshFile = "../meshes/Square_8.msh" # 8 corresponds to 2116 elements 
ResultDirectory = "../results/SizeEffects/"

E = 1e6
nu = 0.
SizeRatios = [sqrt(2.)**power for power in range(1, 19)]
LengthScales = [1./Ratio for Ratio in SizeRatios]
mu = af.ComputeMu(E, nu)

# Essential boundary condition values
u_eq = 0.001
phi_eq = 2.*u_eq

# Traction boundary conditions recovered from essential case
T_eq = 2.0353e3
D_eq = [452.885, 424.636, 379.511, 317.609, 247.632, 182.423, 
        129.755, 90.353, 61.860, 41.616, 27.424, 17.619, 10.974, 
        6.591, 3.802, 2.107, 1.127, 0.587]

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
    CommandLineInput[43:45] = ["-D", str(D_eq[0])]
    CommandLineInput[46] = "0"

    processes = []
    for i in range(0, len(LengthScales)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(i+len(LengthScales)) + ".vtk")
        CommandLineInput[32] = str(mu*LengthScales[i]**2)
        CommandLineInput[44] = str(-D_eq[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
