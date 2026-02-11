import subprocess
import AuxFuncs as af

Executable = "../build/MicromorphicUniaxialExtensionFD"
MeshFile = "../meshes/Square_8.msh" # 8 corresponds to 2116 elements
ResultFile = "../results/UniaxialExtension/FD_micromorphic_result.vtk"

E = 5.6e6
nu = 0.4
ls = 0.01
Lambda= af.ComputeLambda(E, nu)
mu = af.ComputeMu(E, nu)
eta = Lambda
kappa = mu
tau3 = Lambda*ls**2
tau7 = mu*ls**2
u_right = 0.4

def main():
 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", ResultFile])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-eta", str(eta)])
    CommandLineInput.extend(["-nu", "0."])
    CommandLineInput.extend(["-kappa", str(kappa)])
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", "0."])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", str(tau3)])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", str(tau7)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-u", str(u_right)])

    result = subprocess.run(CommandLineInput)
    assert int(result.returncode) == 0, "\033[31mUniaxial Extension Failed\033[0m"

if __name__ == "__main__":
    main()
