import subprocess
from AuxFuncs import ProcessBarrier, RemoveFile

MeshFile = "../meshes/Square_8.msh"
ResultDirectory = "../results/UniaxialExtension/"

a = 5.12
A1 = 60.12
A2 = 86.34
A3 = 2.00
A4 = 203.16
A5 = 43.05
A6 = 42.14

kappa = a*(A1+A2+A4/2.)/6.
sigma = 0.3*kappa
ls = 0.01
tau7 = kappa*ls**2

strains = [0.01*i for i in range(1,21)]

def main():
 
    CommandLineInput = ["../build/problems/MFFDUE"]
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
    CommandLineInput.extend(["-u_x", str(strains[0])])
    CommandLineInput.extend(["-phi_xx", str(-strains[0]/(strains[0]+1.))])
    CommandLineInput.extend(["-phi_yy", "0."])

    RemoveFile(ResultDirectory + "Fung_DOF.csv")
    RemoveFile(ResultDirectory + "Fung_solve_time.csv")
    RemoveFile(ResultDirectory + "Fung_free_energy.csv")

    processes = []
    for i in range(0,len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[52] = str(strains[i])
        CommandLineInput[54] = str(-strains[i]/(strains[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    ProcessBarrier(processes)

    # Non-zero sigma runs
    CommandLineInput[28] = str(sigma)
    processes = []
    for i in range(0,len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(len(strains) + i) + ".vtk")
        CommandLineInput[52] = str(strains[i])
        CommandLineInput[54] = str(-strains[i]/(strains[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    ProcessBarrier(processes)

if __name__ == "__main__":
    main()
