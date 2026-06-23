import subprocess
from meshes.SunSacksMeshes import SquareWithInclusionMeshFile
import problems.MicromorphicFungFDBiaxialExtension as ni # ni = no inclusion
import AuxiliaryFunctions as af

def main():

    CommandLineInput = [str(af.BinaryDir + "MFFDBE")]
    CommandLineInput.extend(["--MeshFile", SquareWithInclusionMeshFile])
    CommandLineInput.extend(["--ResultFile", str(ni.ResultDir + "MicromorphicBiaxialWithInclusion.vtk")])
    CommandLineInput.extend(["-a", str(ni.a)])
    CommandLineInput.extend(["-A1", str(ni.A1)])
    CommandLineInput.extend(["-A2", str(ni.A2)])
    CommandLineInput.extend(["-A3", str(ni.A3)])
    CommandLineInput.extend(["-A4", str(ni.A4)])
    CommandLineInput.extend(["-A5", str(ni.A5)])
    CommandLineInput.extend(["-A6", str(ni.A6)])
    CommandLineInput.extend(["-eta", "0."])
    CommandLineInput.extend(["-nu", "0."])
    CommandLineInput.extend(["-kappa", str(ni.kappa)])
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", "0."])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", "0."])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", str(ni.tau7)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-T", str(ni.T[0]/2.)])
    CommandLineInput.extend(["-phi_xx", str(-ni.u_x[0]/(ni.u_x[0]+1.))])
    CommandLineInput.extend(["-phi_yy", str(-ni.u_y[0]/(ni.u_y[0]+1.))])
    CommandLineInput.extend(["-i", str(ni.increments[1])])

    _ = subprocess.run(CommandLineInput)

if __name__ == "__main__":
    main()
