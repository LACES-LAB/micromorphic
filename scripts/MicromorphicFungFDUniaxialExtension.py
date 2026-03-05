import subprocess
import AuxFuncs as af

Executable = "../build/MicromorphicFungFDUniaxialExtension"
MeshFile = "../meshes/Square_4.msh" # 8 corresponds to 2116 elements
ResultDirectory = "../results/UniaxialExtension/"

E = 20.
nu = 0.4
ls = 0.01
Lambda = af.ComputeLambda(E, nu)
mu = af.ComputeMu(E, nu)
kappa = mu
tau7 = mu*ls**2
strains = [0.03*i for i in range(1,11)]

def main():
 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(1.)])
    CommandLineInput.extend(["-A1", str(Lambda + 2.*mu)])
    CommandLineInput.extend(["-A2", str(Lambda + 2.*mu)])
    CommandLineInput.extend(["-A3", str(Lambda)])
    CommandLineInput.extend(["-A4", str(4.*mu)])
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
    CommandLineInput.extend(["-tau7", str(tau7)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-u_r", str(strains[0])])
    CommandLineInput.extend(["-phi_e", str(-nu*strains[0])])

    processes = []
    for i in range(0,len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[52] = str(strains[i])
        CommandLineInput[54] = str(-nu*strains[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
