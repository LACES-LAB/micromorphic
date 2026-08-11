
import subprocess
from meshes.SingleInclusionMesh import r_inc, MeshFile2
import AuxiliaryFunctions as af
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, kappa

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
# 5 = both Fung cases
# 6 = both isotropic cases
material_model = 7

# Contraction percentages and length scales
prcnts = [4., 8., 12., 16., 20., 24., 28., 32.]
LengthScales = [0.01*r_inc*(2.**i) for i in range(0,9)]

def RunMicromorphicFung():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MFSI")]
    CommandLineInput.extend(["--MeshFile", str(MeshFile2)])
    CommandLineInput.extend(["--VTKResultFile", " "])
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
    CommandLineInput.extend(["-sigma","0."])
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
    CommandLineInput.extend(["-r_inc", str(r_inc)])
    CommandLineInput.extend(["-u_r", " "])
    CommandLineInput.extend(["-i", " "])

    af.RemoveFile(af.ResultDir + "SingleInclusion/micromorphic_Fung_free_energy.csv")

    for i in range(0,len(prcnts)):

        ResultDir = af.ResultDir + "SingleInclusion/"+ str(int(prcnts[i])) + "/"
        CommandLineInput[54] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[56] = str(int((prcnts[i]/prcnts[-1])*200))

        processes = []
        for j in range(0,len(LengthScales)):
            CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(j) + ".vtk")

            if j == (len(LengthScales)-1):
                CommandLineInput.extend(["--CSVResultFile", \
                                         str(af.ResultDir + "SingleInclusion/micromorphic_Fung_free_energy.csv")])

            CommandLineInput[42] = str(kappa*LengthScales[j]**2)
            process = subprocess.Popen(CommandLineInput)
            processes.append(process)

            if j == (len(LengthScales)-1):
                del CommandLineInput[-2:]

        af.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(af.BinaryDir + "micromorphic/MISI")]
    CommandLineInput.extend(["--MeshFile", str(MeshFile2)])
    CommandLineInput.extend(["--VTKResultFile", " "])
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
    CommandLineInput.extend(["-tau7", " "])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["-r_inc", str(r_inc)])
    CommandLineInput.extend(["-u_r", " "])
    CommandLineInput.extend(["-i", " "])

    af.RemoveFile(af.ResultDir + "SingleInclusion/micromorphic_isotropic_free_energy.csv")

    for i in range(0,len(prcnts)):

        ResultDir = af.ResultDir + "SingleInclusion/"+ str(int(prcnts[i])) + "/"
        CommandLineInput[44] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[46] = str(int((prcnts[i]/prcnts[-1])*100))

        processes = []
        for j in range(0,len(LengthScales)):
            CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(j) + ".vtk") 

            if j == (len(LengthScales)-1):
                CommandLineInput.extend(["--CSVResultFile", \
                                         str(af.ResultDir + "SingleInclusion/micromorphic_isotropic_free_energy.csv")])

            CommandLineInput[32] = str(kappa*LengthScales[j]**2)
            process = subprocess.Popen(CommandLineInput)
            processes.append(process)

            if j == (len(LengthScales)-1):
                del CommandLineInput[-2:]

        af.ProcessBarrier(processes)


def RunAffineFung():
    
    CommandLineInput = [str(af.BinaryDir + "affine/AFSI")]
    CommandLineInput.extend(["--MeshFile", str(MeshFile2)])
    CommandLineInput.extend(["--VTKResultFile", " "])
    CommandLineInput.extend(["--CSVResultFile", " "])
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

    af.RemoveFile(af.ResultDir + "SingleInclusion/affine_Fung_free_energy.csv")

    processes = []
    for i in range(0,len(prcnts)):

        ResultDir = af.ResultDir + "SingleInclusion/"+ str(int(prcnts[i])) + "/"
        CommandLineInput[4] = str(ResultDir + "affine_Fung_result.vtk")
        CommandLineInput[6] = str(af.ResultDir + "SingleInclusion/affine_Fung_free_energy.csv")
        CommandLineInput[24] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[26] = str(int((prcnts[i]/prcnts[-1])*200))
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    af.ProcessBarrier(processes)


def RunAffineIsotropic():

    CommandLineInput = [str(af.BinaryDir + "affine/AISI")]
    CommandLineInput.extend(["--MeshFile", str(MeshFile2)])
    CommandLineInput.extend(["--VTKResultFile", " "])
    CommandLineInput.extend(["--CSVResultFile", " "])
    CommandLineInput.extend(["-lambda", "0."])
    CommandLineInput.extend(["-mu", str(kappa)])
    CommandLineInput.extend(["-r_inc", str(r_inc)])
    CommandLineInput.extend(["-u_r", " "])
    CommandLineInput.extend(["-i", " "])

    af.RemoveFile(af.ResultDir + "SingleInclusion/affine_isotropic_free_energy.csv")

    processes = []
    for i in range(0,len(prcnts)):

        ResultDir = af.ResultDir + "SingleInclusion/"+ str(int(prcnts[i])) + "/"
        CommandLineInput[4] = str(ResultDir + "affine_isotropic_result.vtk")
        CommandLineInput[6] = str(af.ResultDir + "SingleInclusion/affine_isotropic_free_energy.csv")
        CommandLineInput[14] = str(-(prcnts[i]/100.)*r_inc)
        CommandLineInput[16] = str(int((prcnts[i]/prcnts[-1])*100))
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
        RunMicromorphicFung()
        RunAffineFung()
    elif material_model == 6:
        RunMicromorphicIsotropic()
        RunAffineIsotropic()
    else:
        raise ValueError("Invalid material model.")
