import subprocess
from meshes.SunSacksMeshes import SquareWithInclusionMeshFile
import AuxiliaryFunctions as af
from problems.BiaxialExtension import ResultDir, a, A1, A2, A3, A4, A5, A6, kappa, tau7

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = affine Fung
material_model = 0

increments = 10
T = 25e3
phi_xx = -0.0522
phi_yy = -0.0734

def RunMicromorphicFung():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFBE")]
    CommandLineInput.extend(["--MeshFile", SquareWithInclusionMeshFile])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "micromorphic_biaxial_with_inclusion.vtk")])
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
    CommandLineInput.extend(["-T", str(T)])
    CommandLineInput.extend(["-phi_xx", str(phi_xx)])
    CommandLineInput.extend(["-phi_yy", str(phi_yy)])
    CommandLineInput.extend(["-i", str(increments)])

    subprocess.run(CommandLineInput)


def RunAffineFung():

    CommandLineInput = [str(af.BinaryDir + "affine/AFBE")]
    CommandLineInput.extend(["--MeshFile", SquareWithInclusionMeshFile])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "affine_biaxial_with_inclusion.vtk")])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-T", str(T)])
    CommandLineInput.extend(["-i", str(increments)])

    subprocess.run(CommandLineInput)


if __name__ == "__main__":
    if material_model == 0:
        RunAffineFung()
        RunMicromorphicFung()
    elif material_model == 1:
        RunAffineFung()
    elif material_model == 2:
        RunMicromorphicFung()
    else:
        raise ValueError("Invalid material model.")
