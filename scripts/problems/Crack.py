import subprocess
import AuxiliaryFunctions as af
from meshes.CrackMesh import h2, L
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, kappa, tau7

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
# 5 = both isotropic cases
material_model = 2

ResultDir = af.ResultDir + "Crack/"
u_y = 3e-2 * L
phi_yy = -u_y/(L+u_y)
Fung_increments = 120
isotropic_increments = 80


# Needs to be translated to length scales and sigma needs to be +/- evaluated
# Used to show scaling of material properties to weaken the crack-tip singularity
factors = [10**(2*i) for i in range(0,3)]

def RunMicromorphicFung():
    
    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFCr")]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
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
    CommandLineInput.extend(["-u_y", str(u_y)])
    CommandLineInput.extend(["-phi_yy", str(phi_yy)])
    CommandLineInput.extend(["-i", str(Fung_increments)])

    processes = []
    for i in range(0, len(h2)):
        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [af.BinaryDir + "micromorphic/MICr"]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-eta", "0."])
    CommandLineInput.extend(["-nu", "0."])
    CommandLineInput.extend(["-kappa", str(kappa)])
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", str(kappa/4.)])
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
    CommandLineInput.extend(["-u_y", str(u_y)])
    CommandLineInput.extend(["-phi_yy", str(phi_yy)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])

    for i in range(0, len(factors)):
        processes = []
        #CommandLineInput[14] = str(kappa*factors[i])
        CommandLineInput[32] = str(tau7*factors[i])

        for j in range(0, len(h2)):
            CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(j) + ".msh")
            CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i*len(h2)+j) + ".vtk")
            process = subprocess.Popen(CommandLineInput)
            processes.append(process)

        af.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(af.BinaryDir + "affine/AFCr")]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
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
        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [str(af.BinaryDir + "affine/AICr")]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", "0"])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-u_y", str(u_y)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])

    processes = []
    for i in range(0, len(h2)):
        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result_" + str(i) + ".vtk")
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
    elif material_model == 5:
        RunMicromorphicIsotropic()
        RunAffineIsotropic()
    else:
        raise ValueError("Invalid material model.")
