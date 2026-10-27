import paths
import problems.aux as pa
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, Lambda, mu
from problems.BiaxialExtension import eta, nu, kappa, tau, sigma, tau3, tau7, tau10
from meshes.UnitSquareMesh import L
import subprocess
from math import sqrt

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
material_model = 0

MeshFile = pa.MeshDir + "Square_6.msh"
ResultDir = pa.ResultDir + "UniaxialExtension/"
pa.CreateDirectory(ResultDir)

# Set values for tau and sigma
tau = eta/3.
sigma = kappa/3.

# Increase effective length scale by factor of 10
tau3 *= 10.**2
tau7 *= 10.**2
tau10 *= 10.**2

E_xx = [0.01*i for i in range(1,21)]
u_x = [L*(sqrt(2.*strain+1.)-1.) for strain in E_xx]
phi_xx = [-u/(L+u) for u in u_x]

Fung_increments = [int(10*(i+1)) for i in range(0, len(u_x))]
isotropic_increments = [int(ni/2) for ni in Fung_increments]

def RunMicromorphicFung():
 
    CommandLineInput = [str(pa.BinaryDir + "micromorphic/MFUE")]
    CommandLineInput.extend(["--mesh_file", str(MeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "micromorphic_Fung_free_energy.csv")])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5",str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-eta", str(eta)])
    CommandLineInput.extend(["-nu", str(nu)])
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
    CommandLineInput.extend(["-tau10", str(tau10)])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-phi", " "])
    CommandLineInput.extend(["-i", " "])

    pa.RemoveFile(ResultDir + "micromorphic_Fung_free_energy.csv")

    processes = []
    for i in range(0,len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[54] = str(u_x[i])
        CommandLineInput[56] = str(phi_xx[i])
        CommandLineInput[58] = str(Fung_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)

    # Non-zero sigma runs
    del CommandLineInput[5:7]
    CommandLineInput[26] = str(tau)
    CommandLineInput[28] = str(sigma)
    processes = []
    for i in range(0,len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(len(u_x) + i) + ".vtk")
        CommandLineInput[52] = str(u_x[i])
        CommandLineInput[54] = str(phi_xx[i])
        CommandLineInput[56] = str(Fung_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(pa.BinaryDir + "micromorphic/MIUE")]
    CommandLineInput.extend(["--mesh_file", MeshFile])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "micromorphic_isotropic_free_energy.csv")])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-eta", str(eta)])
    CommandLineInput.extend(["-nu", str(nu)])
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
    CommandLineInput.extend(["-tau10", str(tau10)])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-phi", " "])
    CommandLineInput.extend(["-i", " "])

    pa.RemoveFile(ResultDir + "micromorphic_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[44] = str(u_x[i])
        CommandLineInput[46] = str(phi_xx[i])
        CommandLineInput[48] = str(isotropic_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)

    # Non-zero sigma runs
    del CommandLineInput[5:7]
    CommandLineInput[16] = str(tau)
    CommandLineInput[18] = str(sigma)
    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(len(u_x) + i) + ".vtk")
        CommandLineInput[42] = str(u_x[i])
        CommandLineInput[44] = str(phi_xx[i])
        CommandLineInput[46] = str(isotropic_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(pa.BinaryDir + "affine/AFUE")]
    CommandLineInput.extend(["--mesh_file", MeshFile])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "affine_Fung_free_energy.csv")])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-i", " "])

    pa.RemoveFile(ResultDir + "affine_Fung_free_energy.csv")

    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[22] = str(u_x[i])
        CommandLineInput[24] = str(Fung_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [pa.BinaryDir + "affine/AIUE"]
    CommandLineInput.extend(["--mesh_file", MeshFile])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "affine_isotropic_free_energy.csv")])
    CommandLineInput.extend(["--lambda", str(Lambda)])
    CommandLineInput.extend(["--mu", str(mu)])
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-i", " "])

    pa.RemoveFile(ResultDir + "affine_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[12] = str(u_x[i])
        CommandLineInput[14] = str(isotropic_increments[i])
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
    else:
        raise ValueError("Invalid material model.")
