import subprocess
import AuxFuncs as af

MeshFile = "../meshes/Square_8.msh"
ResultDirectory = "../results/UniaxialExtension/"

E = 10.
nu = 0.
ls = 0.01
a = 5.*E
Lambda = a*af.ComputeLambda(E, nu)
mu = a*af.ComputeMu(E, nu)
kappa = mu
sigma = 0.3*mu
tau7 = mu*ls**2
strains = [0.03*i for i in range(1,11)]

def main():
 
    CommandLineInput = ["../build/MicromorphicFungFDUniaxialExtension"]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(E)])
    CommandLineInput.extend(["-A2", str(E)])
    CommandLineInput.extend(["-A3", str(E/2.)])
    CommandLineInput.extend(["-A4", str(E/2.)])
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
    CommandLineInput.extend(["-u_x", str(strains[0])])
    CommandLineInput.extend(["-phi_xx", str(-strains[0]/(strains[0]+1.))])
    CommandLineInput.extend(["-phi_yy", str(nu*strains[0]/(-nu*strains[0]+1.))])

    processes = []
    for i in range(0,len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
        CommandLineInput[52] = str(strains[i])
        CommandLineInput[54] = str(-strains[i]/(strains[i]+1.))
        CommandLineInput[56] = str(nu*strains[i]/(-nu*strains[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    # Non-zero sigma runs
    CommandLineInput[28] = str(sigma)
    for i in range(0,len(strains)):
        CommandLineInput[4] = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(len(strains) + i) + ".vtk")
        CommandLineInput[52] = str(strains[i])
        CommandLineInput[54] = str(-strains[i]/(strains[i]+1.))
        CommandLineInput[56] = str(nu*strains[i]/(-nu*strains[i]+1.))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
