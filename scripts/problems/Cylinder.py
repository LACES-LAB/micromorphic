import subprocess
import AuxiliaryFunctions as af
from meshes.CylinderMesh import CylinderMeshFile
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, mu, Lambda
from problems.BiaxialExtension import eta, nu, kappa, tau, sigma, tau3, tau7, tau10
from math import pi
from pathlib import Path

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
# 5 = both isotropic cases
# 6 = both Fung cases
material_model = 1

# Micro displacement gradient boundary condition types:
# 0 = zero-valued micro displacement gradient
# 1 = approxmate micro displacement gradient based on displacement boundary conditions
# 2 = use affine displacement gradient to approximate micro displacement gradient
bc_type = 1

assert (bc_type == 0 or bc_type == 1 or bc_type == 2)
SubResultDirectories = ["zero_phi/", "approx_phi/", "numerical_phi/"]
ResultDir = str(af.ResultDir + "Cylinder/" + str(SubResultDirectories[bc_type]))
Fung_increments = 40
isotropic_increments = 20
psi = (pi/180.) * 15. # Bending half-angle
theta = (pi/180.) * 10. # Torsion half-angle

def RunMicromorphicFung():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFCyl")]
    CommandLineInput.extend(["--mesh_file", str(CylinderMeshFile)])
    CommandLineInput.extend(["--field_result_file", str(ResultDir + "micromorphic_Fung_result.vtk")])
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
    CommandLineInput.extend(["-A20", str(A6)])
    CommandLineInput.extend(["-A21", str((A5+A6)/2.)])
    CommandLineInput.extend(["-eta", str(eta)])
    CommandLineInput.extend(["-nu", str(nu)])
    CommandLineInput.extend(["-kappa", str(kappa)])
    CommandLineInput.extend(["-tau", str(tau)])
    CommandLineInput.extend(["-sigma", str(sigma)])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", str(tau3)])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", str(tau7)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", str(tau10)])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-psi", str(psi)])
    CommandLineInput.extend(["-theta", str(theta)])
    CommandLineInput.extend(["-i", str(Fung_increments)])
    CommandLineInput.extend(["--disp_grad_result_file", str(ResultDir + "affine_Fung_disp_grad.csv")])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    ResultPath = Path(ResultDir)
    ResultPath.mkdir(parents=True, exist_ok=True)

    subprocess.run(CommandLineInput)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MICyl")]
    CommandLineInput.extend(["--mesh_file", str(CylinderMeshFile)])
    CommandLineInput.extend(["--field_result_file", str(ResultDir + "micromorphic_isotropic_result.vtk")])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-eta", str(eta)])
    CommandLineInput.extend(["-nu", str(nu)])
    CommandLineInput.extend(["-kappa", str(kappa)])
    CommandLineInput.extend(["-tau", str(tau)])
    CommandLineInput.extend(["-sigma", str(sigma)])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", str(tau3)])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", str(tau7)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", str(tau10)])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-psi", str(psi)])
    CommandLineInput.extend(["-theta", str(theta)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])
    CommandLineInput.extend(["--disp_grad_result_file", str(ResultDir + "affine_isotropic_disp_grad.csv")])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    ResultPath = Path(ResultDir)
    ResultPath.mkdir(parents=True, exist_ok=True)

    subprocess.run(CommandLineInput)

def RunAffineFung():

    CommandLineInput = [str(af.BinaryDir + "affine/AFCyl")]
    CommandLineInput.extend(["--mesh_file", str(CylinderMeshFile)])
    CommandLineInput.extend(["--field_result_file", str(ResultDir + "affine_Fung_result.vtk")])
    CommandLineInput.extend(["--disp_grad_result_file", str(ResultDir + "affine_Fung_disp_grad.csv")])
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
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    ResultPath = Path(ResultDir)
    ResultPath.mkdir(parents=True, exist_ok=True)

    subprocess.run(CommandLineInput)


def RunAffineIsotropic():

    CommandLineInput = [str(af.BinaryDir + "affine/AICyl")]
    CommandLineInput.extend(["--mesh_file", str(CylinderMeshFile)])
    CommandLineInput.extend(["--field_result_file", str(ResultDir + "affine_isotropic_result.vtk")])
    CommandLineInput.extend(["--disp_grad_result_file", str(ResultDir + "affine_isotropic_disp_grad.csv")])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-psi", str(psi)])
    CommandLineInput.extend(["-theta", str(theta)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    ResultPath = Path(ResultDir)
    ResultPath.mkdir(parents=True, exist_ok=True)

    subprocess.run(CommandLineInput)


if __name__ == "__main__":
    if material_model == 0:
        RunAffineFung()
        RunAffineIsotropic()
        RunMicromorphicFung()
        RunMicromorphicIsotropic()
    elif material_model == 1:
        RunMicromorphicFung()
    elif material_model == 2:
        RunMicromorphicIsotropic()
    elif material_model == 3:
        RunAffineFung()
    elif material_model == 4:
        RunAffineIsotropic()
    elif material_model == 5:
        RunAffineIsotropic()
        RunMicromorphicIsotropic()
    elif material_model == 6:
        RunAffineFung()
        RunMicromorphicFung()
    else:
        raise ValueError("Invalid material model.")
