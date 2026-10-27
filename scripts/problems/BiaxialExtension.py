import paths
import problems.aux as pa
from meshes.SunSacksSquareMesh import SquareMeshFile
import subprocess

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
# 5 = both Fung cases
# 6 = both isotropic cases
material_model = 0

# Micro displacement gradient boundary condition types:
# 0 = zero-valued micro displacement gradient (same as approximate from displacement)
# 1 = use affine displacement gradient to approximate micro displacement gradient
bc_type = 0

assert (bc_type == 0 or bc_type == 1)
SubResultDirectories = ["zero_phi/", "numerical_phi/"]
ResultDir = str(pa.ResultDir + "BiaxialExtension/" + str(SubResultDirectories[bc_type]))
pa.CreateDirectory(ResultDir)

# Affine A_{klmn} tensor
a = 2.32e3
A1 = 71.55
A2 = 55.64
A3 = 10.91
A4 = 65.00
A5 = 2.45
A6 = 23.62

mu = a*(A1+A2+A4/2.)/6. # Equivalent shear modulus
Lambda = abs(a*A3) # Equivalent Lame parameter

# B_{klmn} tensor
eta = Lambda
nu = 0.8*mu
kappa = mu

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
Fung_increments = [6, 12] + [int(25*(i+1)) for i in range(0,len(T)-2)]
isotropic_increments = [3, 5] + [int(10*(i+1)) for i in range(0,len(T)-2)]

def RunMicromorphicFung():

    CommandLineInput = [str(pa.BinaryDir + "micromorphic/MFBE")]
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

    pa.RemoveFile(ResultDir + "micromorphic_Fung_free_energy.csv")

    processes = []
    for i in range(0, len(T)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_Fung_disp_grad_" + str(i) + ".csv")
        CommandLineInput[56] = str(T[i])
        CommandLineInput[58] = str(Fung_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(pa.BinaryDir + "micromorphic/MIBE")]
    CommandLineInput.extend(["--mesh_file", str(SquareMeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "micromorphic_isotropic_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    pa.RemoveFile(ResultDir + "micromorphic_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(T)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_isotropic_disp_grad_" + str(i) + ".csv")
        CommandLineInput[46] = str(T[i])
        CommandLineInput[48] = str(isotropic_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(pa.BinaryDir + "affine/AFBE")]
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

    pa.RemoveFile(ResultDir + "affine_Fung_free_energy.csv")
    
    processes = []
    for i in range(0, len(T)):
        pa.RemoveFile(ResultDir + "affine_Fung_disp_grad_" + str(i) + ".csv")
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_Fung_disp_grad_" + str(i) + ".csv")
        CommandLineInput[24] = str(T[i])
        CommandLineInput[26] = str(Fung_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [str(pa.BinaryDir + "affine/AIBE")]
    CommandLineInput.extend(["--mesh_file", str(SquareMeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ResultDir + "affine_isotropic_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    pa.RemoveFile(ResultDir + "affine_isotropic_free_energy.csv")
    
    processes = []
    for i in range(0, len(T)):
        pa.RemoveFile(ResultDir + "affine_isotropic_disp_grad_" + str(i) + ".csv")
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[8] = str(ResultDir + "affine_isotropic_disp_grad_" + str(i) + ".csv")
        CommandLineInput[14] = str(T[i])
        CommandLineInput[16] = str(isotropic_increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)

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
