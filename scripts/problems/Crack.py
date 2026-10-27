import paths
import problems.aux as pa
from meshes.CrackMesh import h2, L
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, Lambda, mu
from problems.BiaxialExtension import eta, nu, kappa, tau, sigma, tau3, tau7, tau10
import subprocess

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
# 5 = both isotropic cases
material_model = 0

ResultDir = pa.ResultDir + "Crack/"
pa.CreateDirectory(ResultDir)

u_y = 3e-2 * L
phi_yy = u_y / L

# Increase effective length scale
tau3 *= 100.
tau7 *= 100.
tau10 *= 100.

Fung_increments = 120
isotropic_increments = 60

def RunMicromorphicFung():
    
    CommandLineInput = [str(pa.BinaryDir + "micromorphic/MFCr")]
    CommandLineInput.extend(["--mesh_file", " "])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["-a", str(a)]) 
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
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
    CommandLineInput.extend(["-u_y", str(u_y)])
    CommandLineInput.extend(["-phi_yy", str(phi_yy)])
    CommandLineInput.extend(["-i", str(Fung_increments)])

    processes = []
    for i in range(0, len(h2)):
        CommandLineInput[2] = str(pa.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [pa.BinaryDir + "micromorphic/MICr"]
    CommandLineInput.extend(["--mesh_file", " "])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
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
    CommandLineInput.extend(["-u_y", str(u_y)])
    CommandLineInput.extend(["-phi_yy", str(phi_yy)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])

    processes = []
    for i in range(0, len(h2)):
        CommandLineInput[2] = str(pa.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(pa.BinaryDir + "affine/AFCr")]
    CommandLineInput.extend(["--mesh_file", " "])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["-a", str(a)]) 
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-u_y", str(u_y)])
    CommandLineInput.extend(["-i", str(Fung_increments)])

    processes = []
    for i in range(0, len(h2)):
        CommandLineInput[2] = str(pa.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [str(pa.BinaryDir + "affine/AICr")]
    CommandLineInput.extend(["--mesh_file", " "])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-u_y", str(u_y)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])

    processes = []
    for i in range(0, len(h2)):
        CommandLineInput[2] = str(pa.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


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
        RunMicromorphicIsotropic()
        RunAffineIsotropic()
    else:
        raise ValueError("Invalid material model.")
