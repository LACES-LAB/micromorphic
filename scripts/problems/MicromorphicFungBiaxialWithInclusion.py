import subprocess
from meshes.UnitSquareWithInclusionMesh import MeshFile
from problems.MicromorphicFungFDBiaxialExtension import ResultDir, a, A1, A2, A3, A4, A5, A6, kappa, tau7, E11, E22
import AuxiliaryFunctions as af

def main():

    CommandLineInput = [str(af.BinaryDir + "MFFDBE")]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "MicromorphicSquareWithInclusion.vtk")])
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
    CommandLineInput.extend(["-u_x", str(E11[0])])
    CommandLineInput.extend(["-u_y", str(E22[0])])
    CommandLineInput.extend(["-phi_xx", str(-E11[0]/(E11[0]+1.))])
    CommandLineInput.extend(["-phi_yy", str(-E22[0]/(E22[0]+1.))])

    _ = subprocess.run(CommandLineInput)

if __name__ == "__main__":
    main()
