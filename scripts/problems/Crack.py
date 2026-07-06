import subprocess
import AuxiliaryFunctions as af
from meshes.CrackMesh import CrackTipMeshSize
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, kappa

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
material_model = 0

ResultDir = af.ResultDir + "Crack/"

E = 1e6
nu = 0.
LengthScale = 1e-4

mu = af.ComputeMu(E, nu)
Lambda = af.ComputeLambda(E, nu)
b1 = 4.*Lambda
b2 = 4.*mu
g1 = -Lambda
g2 = -mu
A10 = mu*LengthScale**2

Force = 6e3 # Force boundary condition
MicroDisplacementGradient = 0.006 # Micro displacement gradient boundary condition


def RunMicromorphicFung():
    
    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFC")]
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
    CommandLineInput.extend(["-tau7", " "])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["--TopForce", str(Force)])
    CommandLineInput.extend(["--BottomPhi", str(MicroDisplacementGradient)])

    processes = []
    for i in range(0, len(CrackTipMeshSize)):
        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [af.BinaryDir + "micromorphic/MIC"]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-b1", str(b1)])
    CommandLineInput.extend(["-b2", str(b2)])
    CommandLineInput.extend(["-b3", "0."])
    CommandLineInput.extend(["-g1", str(g1)])
    CommandLineInput.extend(["-g2", str(g2)])
    CommandLineInput.extend(["-A1", "0."])
    CommandLineInput.extend(["-A2", "0."])
    CommandLineInput.extend(["-A3", "0."])
    CommandLineInput.extend(["-A4", "0."])
    CommandLineInput.extend(["-A5", "0."])
    CommandLineInput.extend(["-A8", "0."])
    CommandLineInput.extend(["-A10", str(A10)])
    CommandLineInput.extend(["-A11", "0."])
    CommandLineInput.extend(["-A13", "0."])
    CommandLineInput.extend(["-A14", "0."])
    CommandLineInput.extend(["-A15", "0."])
    CommandLineInput.extend(["--TopForce", str(Force)])
    CommandLineInput.extend(["--BottomPhi", str(MicroDisplacementGradient)])

    processes = []
    for i in range(0, len(CrackTipMeshSize)):
        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(af.BinaryDir + "affine/AFC")]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["-a", str(a)]) 
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["--TopForce", str(Force)])
    CommandLineInput.extend(["--BottomPhi", str(MicroDisplacementGradient)])

    processes = []
    for i in range(0, len(CrackTipMeshSize)):
        CommandLineInput[2] = str(af.MeshDir + "Crack_" + str(i) + ".msh")
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [str(af.BinaryDir + "affine/AIC")]
    CommandLineInput.extend(["--MeshFile", " "])
    CommandLineInput.extend(["--ResultFile", " "])
    CommandLineInput.extend(["--mu", str(mu)])
    CommandLineInput.extend(["--lambda", str(Lambda)])
    CommandLineInput.extend(["--TopForce", str(Force)])

    processes = []
    for i in range(0, len(CrackTipMeshSize)):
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
    else:
        raise ValueError("Invalid material model.")
