import subprocess
from meshes.SingleInclusionMesh import r_inc, MeshFile
import AuxiliaryFunctions as af
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6
from problems.BiaxialExtension import Lambda, mu, eta, nu, kappa, tau, sigma
from pathlib import Path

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
# 0 = zero-valued micro displacement gradient
# 1 = approxmate micro displacement gradient based on displacement boundary conditions
# 2 = use affine displacement gradient to approximate micro displacement gradient
bc_type = 1

prcnts = [4., 8., 12., 16., 20., 24., 28., 32.] # Boundary conditions
LengthScales = [(r_inc/2**(4-i)) for i in range(0,6)] # Material length scales
assert (bc_type == 0 or bc_type == 1 or bc_type == 2)
SubResultDirectories = ["zero_phi/", "approx_phi/", "numerical_phi/"]
ParentDirectory = str(af.ResultDir + "SingleInclusion/"  + str(SubResultDirectories[bc_type]))

# Increments
Fung_increments = [int((p/prcnts[-1])*160) for p in prcnts]
isotropic_increments = [int((p/prcnts[-1])*80) for p in prcnts]

def RunMicromorphicFung():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFSI")]
    CommandLineInput.extend(["--mesh_file", str(MeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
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
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", "0."])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", " "])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", " "])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", " "])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-r_inc", str(r_inc)])
    CommandLineInput.extend(["-u_r", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ParentDirectory + "micromorphic_Fung_free_energy.csv")

    for i in range(0,len(prcnts)):

        ResultDir = ParentDirectory + str(int(prcnts[i])) + "/"
        ResultPath = Path(ResultDir)
        ResultPath.mkdir(parents=True, exist_ok=True)

        CommandLineInput[6] = str(ResultDir + "affine_Fung_disp_grad.csv")
        CommandLineInput[56] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[58] = str(Fung_increments[i])

        processes = []
        for j in range(0,len(LengthScales)):
            CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(j) + ".vtk")

            if j == (len(LengthScales)-1):
                CommandLineInput.extend(["--free_energy_result_file", \
                                         str(ParentDirectory + "micromorphic_Fung_free_energy.csv")])

            CommandLineInput[36] = str(eta*LengthScales[j]**2)
            CommandLineInput[44] = str(kappa*LengthScales[j]**2)
            CommandLineInput[50] = str(nu*LengthScales[j]**2)
            process = subprocess.Popen(CommandLineInput)
            processes.append(process)

            if j == (len(LengthScales)-1):
                del CommandLineInput[-2:]

        af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MISI")]
    CommandLineInput.extend(["--mesh_file", str(MeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-eta", str(eta)])
    CommandLineInput.extend(["-nu", str(nu)])
    CommandLineInput.extend(["-kappa", str(kappa)])
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", "0."])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", " "])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", " "])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", " "])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-r_inc", str(r_inc)])
    CommandLineInput.extend(["-u_r", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ParentDirectory + "micromorphic_isotropic_free_energy.csv")

    for i in range(0,len(prcnts)):

        ResultDir = ParentDirectory + str(int(prcnts[i])) + "/"
        ResultPath = Path(ResultDir)
        ResultPath.mkdir(parents=True, exist_ok=True)

        CommandLineInput[6] = str(ResultDir + "affine_isotropic_disp_grad.csv")
        CommandLineInput[46] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[48] = str(isotropic_increments[i])

        processes = []
        for j in range(0,len(LengthScales)):
            CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(j) + ".vtk") 

            if j == (len(LengthScales)-1):
                    CommandLineInput.extend(["--free_energy_result_file", str(ParentDirectory + "micromorphic_isotropic_free_energy.csv")])

            CommandLineInput[26] = str(eta*LengthScales[j]**2)
            CommandLineInput[34] = str(kappa*LengthScales[j]**2)
            CommandLineInput[40] = str(nu*LengthScales[j]**2)

            process = subprocess.Popen(CommandLineInput)
            processes.append(process)

            if j == (len(LengthScales)-1):
                del CommandLineInput[-2:]

        af.ProcessBarrier(processes)


def RunAffineFung():
    
    CommandLineInput = [str(af.BinaryDir + "affine/AFSI")]
    CommandLineInput.extend(["--mesh_file", str(MeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ParentDirectory + "affine_Fung_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-a", str(a)]) 
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["-r_inc", str(r_inc)])
    CommandLineInput.extend(["-u_r", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ParentDirectory + "affine_Fung_free_energy.csv")

    processes = []
    for i in range(0,len(prcnts)):

        ResultDir = ParentDirectory + str(int(prcnts[i])) + "/"
        ResultPath = Path(ResultDir)
        ResultPath.mkdir(parents=True, exist_ok=True)

        CommandLineInput[4] = str(ResultDir + "affine_Fung_result.vtk")
        CommandLineInput[8] = str(ResultDir + "affine_Fung_disp_grad.csv")
        CommandLineInput[26] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[28] = str(Fung_increments[i])

        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [str(af.BinaryDir + "affine/AISI")]
    CommandLineInput.extend(["--mesh_file", str(MeshFile)])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["--free_energy_result_file", str(ParentDirectory + "affine_isotropic_free_energy.csv")])
    CommandLineInput.extend(["--disp_grad_result_file", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-r_inc", str(r_inc)])
    CommandLineInput.extend(["-u_r", " "])
    CommandLineInput.extend(["-i", " "])
    CommandLineInput.extend(["--bc_type", str(bc_type)])

    af.RemoveFile(ParentDirectory + "affine_isotropic_free_energy.csv")

    processes = []
    for i in range(0,len(prcnts)):

        ResultDir = ParentDirectory + str(int(prcnts[i])) + "/"
        ResultPath = Path(ResultDir)
        ResultPath.mkdir(parents=True, exist_ok=True)

        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result.vtk")
        CommandLineInput[8] = str(ResultDir + "affine_isotropic_disp_grad.csv")
        CommandLineInput[16] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[18] = str(isotropic_increments[i])

        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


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
        RunAffineFung()
        RunMicromorphicFung()
    elif material_model == 6:
        RunAffineIsotropic()
        RunMicromorphicIsotropic()
    else:
        raise ValueError("Invalid material model.")
