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
# 5 = both Fung cases
# 6 = both isotropic cases
material_model = 5

# Micro displacement gradient boundary condition types:
# 0 = zero-valued micro displacement gradient (same as approximate from displacement)
# 1 = use affine displacement gradient to approximate micro displacement gradient
bc_type = 0

assert (bc_type == 0 or bc_type == 1)
SubResultDirectories = ["zero_phi/", "numerical_phi/"]
ResultDir = str(af.ResultDir + "BiaxialExtension/" + str(SubResultDirectories[bc_type]))
ResultPath = Path(ResultDir)
ResultPath.mkdir(parents=True, exist_ok=True)

# Affine A_{klmn} tensor
a_a = 2.79e3
A1_a = 93.34
A2_a = 64.21
A3_a = -8.22
A4_a = 40.00
A5_a = 1.21
A6_a = 15.62

mu_a = a_a*(A1_a+A2_a+A4_a/2.)/6. # Equivalent shear modulus
Lambda_a = abs(a_a*A3_a) # Equivalent Lame parameter

# Micromorphic A_{klmn} tensor
a_m = 2.79e3
A1_m = 93.34
A2_m = 64.21
A3_m = -8.22
A4_m = 40.00
A5_m = 1.21
A6_m = 15.62

mu_m = a_m*(A1_m+A2_m+A4_m/2.)/6. # Equivalent shear modulus
Lambda_m = abs(a_m*A3_m) # Equivalent Lame parameter

# B_{klmn} tensor
eta = Lambda_m
nu = 0.8*mu_m
kappa = mu_m

# C_{klmnpq} tensor
ls = 0.001
tau3 = eta*ls**2
tau7 = kappa*ls**2
tau10 = nu*ls**2

# D_{klmn} tensor
tau = 0.
sigma = 0.

# Tractions
T = [12.5e3, 25e3] + [50e3*i for i in range(1,21)]

# Increments for each formulation
Fung_increments = [3, 6] + [int(12*(i+1)) for i in range(0,len(T)-2)]
isotropic_increments = [2, 4] + [int(8*(i+1)) for i in range(0,len(T)-2)]

def RunMicromorphicFung():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFBE")]
    CommandLineInput.extend(["--mesh_file", str(SquareMeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "micromorphic_Fung_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-a", str(a_m)])
    CommandLineInput.extend(["-A1", str(A1_m)])
    CommandLineInput.extend(["-A2", str(A2_m)])
    CommandLineInput.extend(["-A3", str(A3_m)])
    CommandLineInput.extend(["-A4", str(A4_m)])
    CommandLineInput.extend(["-A5",str(A5_m)])
    CommandLineInput.extend(["-A6", str(A6_m)])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ResultDir + "micromorphic_Fung_free_energy.csv")

    processes = []
    for i in range(0, len(T)):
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
    CommandLineInput.extend(["-lambda", str(Lambda_m)])
    CommandLineInput.extend(["-mu", str(mu_m)])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ResultDir + "micromorphic_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(T)):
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
    CommandLineInput.extend(["-a", str(a_a)])
    CommandLineInput.extend(["-A1", str(A1_a)])
    CommandLineInput.extend(["-A2", str(A2_a)])
    CommandLineInput.extend(["-A3", str(A3_a)])
    CommandLineInput.extend(["-A4", str(A4_a)])
    CommandLineInput.extend(["-A5", str(A5_a)])
    CommandLineInput.extend(["-A6", str(A6_a)])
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
    CommandLineInput.extend(["-lambda", str(Lambda_a)])
    CommandLineInput.extend(["-mu", str(mu_a)])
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
        RunAffineFung()
        RunMicromorphicFung()
    elif material_model == 6:
        RunAffineIsotropic()
        RunMicromorphicIsotropic()
    else:
        raise ValueError("Invalid material model.")
