import subprocess
from problems.MicromorphicFungFDUniaxialExtension import MeshFile, ResultDir, kappa, tau7, sigma, E11
import AuxiliaryFunctions as af

def main():

    CommandLineInput = [str(af.BinaryDir + "MFDUE")]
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
    CommandLineInput.extend(["-u", str(E11[0])])
    CommandLineInput.extend(["-phi", str(-E11[0]/(E11[0]+1.))])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "isotropic_DOF.csv")
    af.RemoveFile(ResultDir + "istropic_solve_time.csv")
    af.RemoveFile(ResultDir + "istropic_free_energy.csv")

    processes = []
    for i in range(0, len(E11)):
        CommandLineInput[4] = str(ResultDir + "FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[42] = str(E11[i])
        CommandLineInput[44] = str(-E11[i]/(E11[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

    # Non-zero sigma runs
    CommandLineInput[18] = str(sigma)
    CommandLineInput[46] = "0"
    processes = []
    for i in range(0, len(E11)):
        CommandLineInput[4] = str(ResultDir + "FD_micromorphic_result_" + str(len(E11) + i) + ".vtk")
        CommandLineInput[42] = str(E11[i])
        CommandLineInput[44] = str(-E11[i]/(E11[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

if __name__ == "__main__":
    main()
