import subprocess
from meshes.SunSacksMeshes import SquareMeshFile, L
import AuxiliaryFunctions as af
from math import sqrt

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
material_model = 0

ResultDir = af.ResultDir + "BiaxialExtension/"

a = 2.82e3
A1 = 133.93
A2 = 84.59
A3 = -31.10
A4 = 136.93
A5 = 18.88
A6 = 31.44

kappa = a*(A1+A2+A4/2.)/6. # Equivalent to shear modulus
ls = 0.004 # Artificially large length scale
tau7 = kappa*ls**2

T = [12.5e3, 25e3] + [50e3*i for i in range(1,21)]

def RunMicromorphicFung():

    increments = [3, 5] + [int(10*(i+1)) for i in range(0,len(T))]

    # Strain based on linear interpolation from max observed affine strains
    E_xx = [0.0396, 0.0566, 0.0734, 0.089, 0.0977, 0.1035, 0.108, 0.1115, 0.1144, 0.1169, 0.1191, 
            0.1211, 0.1228, 0.1244, 0.1258, 0.1271, 0.1283, 0.1294, 0.1305, 0.1315, 0.1324, 0.1333]
    E_yy = [0.0578, 0.0824, 0.1063, 0.1286, 0.1409, 0.1492, 0.1554, 0.1604, 0.1646, 0.1681, 0.1712, 
            0.1739, 0.1764, 0.1786, 0.1806, 0.1824, 0.1842, 0.1857, 0.1872, 0.1886, 0.1899, 0.1912]

    u_x = [L*(sqrt(2.*strain+1.)-1.) for strain in E_xx]
    u_y = [L*(sqrt(2.*strain+1.)-1.) for strain in E_yy]

    phi_xx = [-u/(L+u) for u in u_x]
    phi_yy = [-u/(L+u) for u in u_y]
 
    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFBE")]
    CommandLineInput.extend(["--MeshFile", SquareMeshFile])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-phi_xx", " "])
    CommandLineInput.extend(["-phi_yy", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "micromorphic_Fung_DOF.csv")
    af.RemoveFile(ResultDir + "micromorphic_Fung_solve_time.csv")
    af.RemoveFile(ResultDir + "micromorphic_Fung_free_energy.csv")

    processes = []
    for i in range(0,len(T)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[52] = str(T[i])
        CommandLineInput[54] = str(phi_xx[i])
        CommandLineInput[56] = str(phi_yy[i])
        CommandLineInput[58] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    # Strain based on linear interpolation from max observed strains
    E = [1.75*(T[i]/T[-1]) for i in range(0,len(T))] 
    u = [L*(sqrt(2.*strain+1.)-1.) for strain in E]
    phi = [-displacement/(L+displacement) for displacement in u]
    increments = [1, 2] + [int(5*(i+1)) for i in range(0,len(T))]

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MIBE")]
    CommandLineInput.extend(["--MeshFile", SquareMeshFile])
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
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-phi", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "micromorphic_isotropic_DOF.csv")
    af.RemoveFile(ResultDir + "micromorphic_isotropic_solve_time.csv")
    af.RemoveFile(ResultDir + "micromorphic_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(T)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[42] = str(T[i])
        CommandLineInput[44] = str(phi[i])
        CommandLineInput[46] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineFung():

    increments = [3, 5] + [int(10*(i+1)) for i in range(0,len(T))]

    CommandLineInput = [str(af.BinaryDir + "affine/AFBE")]
    CommandLineInput.extend(["--MeshFile", SquareMeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(a)])
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "affine_Fung_DOF.csv")
    af.RemoveFile(ResultDir + "affine_Fung_solve_time.csv")
    af.RemoveFile(ResultDir + "affine_Fung_free_energy.csv")

    processes = []
    for i in range(0, len(T)):
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[20] = str(T[i])
        CommandLineInput[22] = str(increments[i])
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineIsotropic():

    increments = [1, 2] + [int(5*(i+1)) for i in range(0,len(T))]

    CommandLineInput = [str(af.BinaryDir + "affine/AIBE")]
    CommandLineInput.extend(["--MeshFile", SquareMeshFile])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-T", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["-o", "1"])

    af.RemoveFile(ResultDir + "affine_isotropic_DOF.csv")
    af.RemoveFile(ResultDir + "affine_isotropic_solve_time.csv")
    af.RemoveFile(ResultDir + "affine_isotropic_free_energy.csv")

    processes = []
    for i in range(0, len(T)):
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[10] = str(T[i])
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
