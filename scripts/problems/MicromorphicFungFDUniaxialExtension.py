import subprocess
import AuxiliaryFunctions as af

MeshFile = af.MeshDir + "Square_8.msh"
ResultDir = af.ResultDir + "UniaxialExtension/"

a, A1, A2, A3, A4, A5, A6 = af.GetSunSacksProperties()
A5 = 0.
A6 = 0.
kappa = a*(A1+A2+A4/2.)/6.
sigma = 0.3*kappa
ls = 0.01
tau7 = kappa*ls**2

E11 = [0.01*i for i in range(1,21)]

def main():
 
    CommandLineInput = [str(af.BinaryDir + "MFFDUE")]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5",str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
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

    af.RemoveFile(ResultDir + "Fung_DOF.csv")
    af.RemoveFile(ResultDir + "Fung_solve_time.csv")
    af.RemoveFile(ResultDir + "Fung_free_energy.csv")

    processes = []
    for i in range(0,len(E11)):
        CommandLineInput[4] = str(ResultDir + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[52] = str(E11[i])
        CommandLineInput[54] = str(-E11[i]/(E11[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

    # Non-zero sigma runs
    CommandLineInput[28] = str(sigma)
    CommandLineInput[56] = "0"
    processes = []
    for i in range(0,len(E11)):
        CommandLineInput[4] = str(ResultDir + "Fung_FD_micromorphic_result_" + str(len(E11) + i) + ".vtk")
        CommandLineInput[52] = str(E11[i])
        CommandLineInput[54] = str(-E11[i]/(E11[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

if __name__ == "__main__":
    main()
