import subprocess
import AuxiliaryFunctions as af
from meshes.SunSacksMeshes import SquareMeshFile, L

ResultDir = af.ResultDir + "BiaxialExtension/"

a = 4.80e3
A1 = 64.99
A2 = 43.55
A3 = 1.67
A4 = 2.47
A5 = -5.25
A6 = 2.46

kappa = a*(A1+A2+A4/2.)/6.
ls = 0.002
tau7 = kappa*ls**2

T = [50e3*i for i in range(1,21)]
increments = [int(10*i) for i in range(1,len(T)+1)]

E11 = [(1./1.71)*i for i in range(1,len(T)+1)] 
E22 = [(1.71*strain - 0.04) for strain in E11]

u_x = [L*strain for strain in E11]
u_y = [L*strain for strain in E22]

def main():
 
    CommandLineInput = [str(af.BinaryDir + "MFFDBE")]
    CommandLineInput.extend(["--MeshFile", SquareMeshFile])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-phi_xx", " "])
    CommandLineInput.extend(["-phi_yy", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "Fung_DOF.csv")
    af.RemoveFile(ResultDir + "Fung_solve_time.csv")
    af.RemoveFile(ResultDir + "Fung_free_energy.csv")

    processes = []
    for i in range(0,len(T)):
        CommandLineInput[4] = str(ResultDir + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[52] = str(T[i])
        CommandLineInput[54] = str(-u_x[i]/(u_x[i]+1.))
        CommandLineInput[56] = str(-u_y[i]/(u_y[i]+1.))
        CommandLineInput[58] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

if __name__ == "__main__":
    main()
