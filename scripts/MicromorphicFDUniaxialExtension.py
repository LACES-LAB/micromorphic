import subprocess
import AuxFuncs as af
from MicromorphicFungFDUniaxialExtension import MeshFile, ResultDirectory
from MicromorphicFungFDUniaxialExtension import nu, Lambda, mu, kappa, tau7, strains

Executable = "../build/MicromorphicFDUniaxialExtension"

def main():
 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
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
    CommandLineInput.extend(["-tau7", str(tau7)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-u_r", str(strains[0])])
    CommandLineInput.extend(["-phi_e", str(-nu*strains[0])])

    processes = []
    for i in range(0,len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[42] = str(strains[i])
        CommandLineInput[44] = str(-nu*strains[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
