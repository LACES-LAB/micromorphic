import subprocess
from MicromorphicFungFDUniaxialExtension import a, A1, A2, A3, A4, A5, A6, kappa

MeshFile = "../meshes/UnitSquareWithInclusion.msh"
ResultDirectory = "../results/UniaxialExtension/"

ls = 0.2
tau7 = kappa*ls**2
strain = 0.01

def main():
 
    CommandLineInput = ["../build/problems/MFFDUE"]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", str(ResultDirectory + "MicromorphicSquareWithInclusion.vtk")])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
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
    CommandLineInput.extend(["-u_x", str(strain)])
    CommandLineInput.extend(["-phi_xx", str(-strain/(strain+1.))])
    CommandLineInput.extend(["-phi_yy", "0."])

    _ = subprocess.run(CommandLineInput)

if __name__ == "__main__":
    main()
