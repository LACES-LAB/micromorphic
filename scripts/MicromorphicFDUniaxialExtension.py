import subprocess
from MicromorphicFungFDUniaxialExtension import MeshFile, ResultDirectory
from MicromorphicFungFDUniaxialExtension import kappa, tau7, strains, sigma
from AuxFuncs import ProcessBarrier, RemoveFile

def main():

    CommandLineInput = ["../build/problems/MFDUE"]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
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
    CommandLineInput.extend(["-u_x", str(strains[0])])
    CommandLineInput.extend(["-phi_xx", str(-strains[0]/(strains[0]+1.))])
    CommandLineInput.extend(["-phi_yy", "0."])

    RemoveFile(ResultDirectory + "isotropic_DOF.csv")
    RemoveFile(ResultDirectory + "istropic_solve_time.csv")
    RemoveFile(ResultDirectory + "istropic_free_energy.csv")

    processes = []
    for i in range(0, len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[42] = str(strains[i])
        CommandLineInput[44] = str(-strains[i]/(strains[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    ProcessBarrier(processes)

    # Non-zero sigma runs
    CommandLineInput[18] = str(sigma)
    processes = []
    for i in range(0, len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "FD_micromorphic_result_" + str(len(strains) + i) + ".vtk")
        CommandLineInput[42] = str(strains[i])
        CommandLineInput[44] = str(-strains[i]/(strains[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    ProcessBarrier(processes)

if __name__ == "__main__":
    main()
