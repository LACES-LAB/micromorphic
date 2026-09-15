import subprocess
from meshes.SunSacksSquareMesh import SquareMeshFile
import AuxiliaryFunctions as af
from pathlib import Path

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
# 5 = both isotropic cases
# 6 = both Fung cases
material_model = 0

# Micro displacement gradient boundary condition types:
# 0 = zero-valued micro displacement gradient (same as approximate from displacement)
# 1 = use affine displacement gradient to approximate micro displacement gradient
bc_type = 1

assert (bc_type == 0 or bc_type == 1)
SubResultDirectories = ["zero_phi/", "numerical_phi/"]
ResultDir = str(af.ResultDir + "BiaxialExtension/" + str(SubResultDirectories[bc_type]))
ResultPath = Path(ResultDir)
ResultPath.mkdir(parents=True, exist_ok=True)

a = 2.82e3
A1 = 133.93
A2 = 84.59
A3 = -31.10
A4 = 136.93
A5 = 18.88
A6 = 31.44

kappa = 0.5*(a*(A1+A2+A4/2.)/6.) # Equivalent to shear modulus
nu = 0.9*kappa
ls = 0.001 # 1 mm length scale
tau7 = kappa*ls**2

T = [12.5e3, 25e3] + [50e3*i for i in range(1,21)]

Fung_increments = [3, 5] + [int(10*(i+1)) for i in range(0,len(T))]
isotropic_increments = [1, 2] + [int(5*(i+1)) for i in range(0,len(T))]

def RunMicromorphicFung():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFBE")]
    CommandLineInput.extend(["--mesh_file", str(SquareMeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "micromorphic_Fung_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5",str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-eta", "0."])
    CommandLineInput.extend(["-nu", str(nu)])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ResultDir + "micromorphic_Fung_free_energy.csv")

    processes = []
    for i in range(0,len(T)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_Fung_disp_grad_" + str(i) + ".csv")
        CommandLineInput[56] = str(T[i])
        CommandLineInput[58] = str(Fung_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MIBE")]
    CommandLineInput.extend(["--mesh_file", str(SquareMeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "micromorphic_isotropic_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-eta", "0."])
    CommandLineInput.extend(["-nu", str(nu)])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ResultDir + "micromorphic_isotropic_free_energy.csv")

    processes = []
    for i in range(0,len(T)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_isotropic_disp_grad_" + str(i) + ".csv")
        CommandLineInput[46] = str(T[i])
        CommandLineInput[48] = str(isotropic_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(af.BinaryDir + "affine/AFBE")]
    CommandLineInput.extend(["--mesh_file", str(SquareMeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "affine_Fung_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ResultDir + "affine_Fung_free_energy.csv")
    
    processes = []
    for i in range(0, len(T)):
        af.RemoveFile(ResultDir + "affine_Fung_disp_grad_" + str(i) + ".csv")
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_Fung_disp_grad_" + str(i) + ".csv")
        CommandLineInput[24] = str(T[i])
        CommandLineInput[26] = str(Fung_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [str(af.BinaryDir + "affine/AIBE")]
    CommandLineInput.extend(["--mesh_file", str(SquareMeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "affine_isotropic_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ResultDir + "affine_isotropic_free_energy.csv")
    
    processes = []
    for i in range(0, len(T)):
        af.RemoveFile(ResultDir + "affine_isotropic_disp_grad_" + str(i) + ".csv")
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_isotropic_disp_grad_" + str(i) + ".csv")
        CommandLineInput[14] = str(T[i])
        CommandLineInput[16] = str(isotropic_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)

if __name__ == "__main__":
    if material_model == 0: # Affine models are run first to output displacement gradient data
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
