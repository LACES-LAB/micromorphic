import subprocess
import AuxiliaryFunctions as af
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, kappa
from math import sqrt
from meshes.SquareMesh import L

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
material_model = 0

MeshFile = af.MeshDir + "Square_4.msh"
ResultDir = af.ResultDir + "UniaxialExtension/"
sigma = kappa/4.
ls = 0.01
tau7 = kappa*ls**2

E_xx = [0.01*i for i in range(1,21)]
u_x = [L*(sqrt(2.*strain+1.)-1.) for strain in E_xx]
phi_xx = [-u/(L+u) for u in u_x]

def RunMicromorphicFung():

    increments = [10*(i+1) for i in range(0, len(u_x))]
 
    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFUE")]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5",str(A5)])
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
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-phi", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "micromorphic_Fung_DOF.csv")
    af.RemoveFile(ResultDir + "micromorphic_Fung_solve_time.csv")
    af.RemoveFile(ResultDir + "micromorphic_Fung_free_energy.csv")

    processes = []
    for i in range(0,len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[52] = str(u_x[i])
        CommandLineInput[54] = str(phi_xx[i])
        CommandLineInput[56] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

    # Non-zero sigma runs
    CommandLineInput[28] = str(sigma)
    CommandLineInput[58] = "0"
    processes = []
    for i in range(0,len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(len(u_x) + i) + ".vtk")
        CommandLineInput[52] = str(u_x[i])
        CommandLineInput[54] = str(phi_xx[i])
        CommandLineInput[56] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():
    
    increments = [5*(i+1) for i in range(0, len(u_x))]

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MIUE")]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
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
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-phi", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "micromorphic_isotropic_DOF.csv")
    af.RemoveFile(ResultDir + "micromorphic_isotropic_solve_time.csv")
    af.RemoveFile(ResultDir + "micromorphic_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[42] = str(u_x[i])
        CommandLineInput[44] = str(phi_xx[i])
        CommandLineInput[46] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

    # Non-zero sigma runs
    CommandLineInput[18] = str(sigma)
    CommandLineInput[48] = "0"
    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(len(u_x) + i) + ".vtk")
        CommandLineInput[42] = str(u_x[i])
        CommandLineInput[44] = str(phi_xx[i])
        CommandLineInput[46] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineFung():
    
    increments = [10*(i+1) for i in range(0, len(u_x))]

    CommandLineInput = [str(af.BinaryDir + "affine/AFUE")]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "affine_Fung_DOF.csv")
    af.RemoveFile(ResultDir + "affine_Fung_solve_time.csv")
    af.RemoveFile(ResultDir + "affine_Fung_free_energy.csv")

    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[20] = str(u_x[i])
        CommandLineInput[22] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineIsotropic():

    increments = [5*(i+1) for i in range(0, len(u_x))]

    CommandLineInput = [af.BinaryDir + "affine/AIUE"]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["--lambda", "0."])
    CommandLineInput.extend(["--mu", str(kappa)])
    CommandLineInput.extend(["-u", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "affine_isotropic_DOF.csv")
    af.RemoveFile(ResultDir + "affine_isotropic_solve_time.csv")
    af.RemoveFile(ResultDir + "affine_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(u_x)):
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[10] = str(u_x[i])
        CommandLineInput[12] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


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
