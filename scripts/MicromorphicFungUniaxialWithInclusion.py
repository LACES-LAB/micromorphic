import subprocess
import AuxFuncs as af

MeshFile = "../meshes/UnitSquareWithInclusion.msh"
ResultDirectory = "../results/UniaxialExtension/"

E = 10.
nu = 0.
ls = 0.2
a = 5.*E
kappa = a*af.ComputeMu(E, nu)
tau7 = kappa*ls**2
strain = 0.01

def main():
 
    CommandLineInput = ["../build/MicromorphicFungFDUniaxialExtension"]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", str(ResultDirectory + "MicromorphicSquareWithInclusion.vtk")])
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
    CommandLineInput.extend(["-u_x", str(strain)])
    CommandLineInput.extend(["-phi_xx", str(-strain/(strain+1.))])
    CommandLineInput.extend(["-phi_yy", str(nu*strain/(-nu*strain+1.))])

    _ = subprocess.run(CommandLineInput)

if __name__ == "__main__":
    main()
