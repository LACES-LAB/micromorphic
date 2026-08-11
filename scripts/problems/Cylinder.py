import subprocess
import AuxiliaryFunctions as af
from meshes.CylinderMesh import CylinderMeshFile
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, kappa, tau7
from math import pi

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
# 5 = both micromorphic cases
material_model = 0

ResultDir = af.ResultDir + "Cylinder/"
Fung_increments = 20
isotropic_increments = 10
psi = (pi/180.) * 10. # Bending half-angle
theta = (pi/180.) * 15. # Torsion half-angle

def RunMicromorphicFung():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFCyl")]
    CommandLineInput.extend(["--MeshFile", str(CylinderMeshFile)])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "micromorphic_Fung_result_0.vtk")])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-A7", str((A5+A6)/2.)])
    CommandLineInput.extend(["-A8", str(0.)])
    CommandLineInput.extend(["-A9", str(0.)])
    CommandLineInput.extend(["-A10", str((A1+A2)/2.)])
    CommandLineInput.extend(["-A11", str(A3)])
    CommandLineInput.extend(["-A12", str(A3)])
    CommandLineInput.extend(["-A13", str(A4)])
    CommandLineInput.extend(["-A14", str(A5)])
    CommandLineInput.extend(["-A15", str(A6)])
    CommandLineInput.extend(["-A16", str((A5+A6)/2.)])
    CommandLineInput.extend(["-A17", str(0.)])
    CommandLineInput.extend(["-A18", str(A4)])
    CommandLineInput.extend(["-A19", str(A5)])
    CommandLineInput.extend(["-A20", str(A3)])
    CommandLineInput.extend(["-A21", str((A5+A6)/2.)])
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
    CommandLineInput.extend(["-psi", str(psi)])
    CommandLineInput.extend(["-theta", str(theta)])
    CommandLineInput.extend(["-i", str(Fung_increments)])
    CommandLineInput.extend(["--phi_bc_type", "0"])

    processes = []

    # Zero-valued phi boundary conditions
    process = subprocess.Popen(CommandLineInput)
    processes.append(process)

    # Mimimal Helmholtz energy phi boundary conditions
    CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_1.vtk")
    CommandLineInput[-1] = str(1)
    process = subprocess.Popen(CommandLineInput)
    processes.append(process)
    
    af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MICyl")]
    CommandLineInput.extend(["--MeshFile", str(CylinderMeshFile)])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "micromorphic_isotropic_result_0.vtk")])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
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
    CommandLineInput.extend(["-psi", str(psi)])
    CommandLineInput.extend(["-theta", str(theta)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])
    CommandLineInput.extend(["--phi_bc_type", "0"])

    processes = []

    # Zero-valued phi boundary conditions
    process = subprocess.Popen(CommandLineInput)
    processes.append(process)

    # Mimimal Helmholtz energy phi boundary conditions
    CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_1.vtk")
    CommandLineInput[-1] = str(1)
    process = subprocess.Popen(CommandLineInput)
    processes.append(process)
    
    af.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(af.BinaryDir + "affine/AFCyl")]
    CommandLineInput.extend(["--MeshFile", str(CylinderMeshFile)])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "affine_Fung_result.vtk")])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-A7", str((A5+A6)/2.)])
    CommandLineInput.extend(["-A8", str(0.)])
    CommandLineInput.extend(["-A9", str(0.)])
    CommandLineInput.extend(["-A10", str((A1+A2)/2.)])
    CommandLineInput.extend(["-A11", str(A3)])
    CommandLineInput.extend(["-A12", str(A3)])
    CommandLineInput.extend(["-A13", str(A4)])
    CommandLineInput.extend(["-A14", str(A5)])
    CommandLineInput.extend(["-A15", str(A6)])
    CommandLineInput.extend(["-A16", str((A5+A6)/2.)])
    CommandLineInput.extend(["-A17", str(0.)])
    CommandLineInput.extend(["-A18", str(A4)])
    CommandLineInput.extend(["-A19", str(A5)])
    CommandLineInput.extend(["-A20", str(A3)])
    CommandLineInput.extend(["-A21", str((A5+A6)/2.)])
    CommandLineInput.extend(["-psi", str(psi)])
    CommandLineInput.extend(["-theta", str(theta)])
    CommandLineInput.extend(["-i", str(Fung_increments)])

    subprocess.run(CommandLineInput)


def RunAffineIsotropic():

    CommandLineInput = [str(af.BinaryDir + "affine/AICyl")]
    CommandLineInput.extend(["--MeshFile", str(CylinderMeshFile)])
    CommandLineInput.extend(["--ResultFile", str(ResultDir + "affine_isotropic_result.vtk")])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-psi", str(psi)])
    CommandLineInput.extend(["-theta", str(theta)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])

    subprocess.run(CommandLineInput)


if __name__ == "__main__":
    if material_model == 0:
        RunMicromorphicFung()
        RunMicromorphicIsotropic()
        RunAffineFung()
        RunAffineIsotropic()
    elif material_model == 1:
        RunMicromorphicFung()
    elif material_model == 2:
        RunMicromorphicIsotropic()
    elif material_model == 3:
        RunAffineFung()
    elif material_model == 4:
        RunAffineIsotropic()
    elif material_model == 5:
        RunMicromorphicFung()
        RunMicromorphicIsotropic()
    else:
        raise ValueError("Invalid material model.")
