import paths
import problems.aux as pa
from meshes.DoubleInclusionMesh import InclusionRadius, InclusionSpacing, MeshFile
from problems.BiaxialExtension import a, A1, A2, A3, A4, A5, A6, Lambda, mu
from problems.BiaxialExtension import eta, nu, kappa, tau, sigma
import subprocess

# Material models:
# 0 = all
# 1 = micromorphic Fung
# 2 = micromorphic isotropic
# 3 = affine Fung
# 4 = affine isotropic
material_model = 0

ResultDir = pa.ResultDir + "DoubleInclusion/"
pa.CreateDirectory(ResultDir)

LengthScales = [InclusionRadius*i for i in range(1,7)]
u_r = -0.4*InclusionRadius

Fung_increments = 200
isotropic_increments = 100

def RunMicromorphicFung():

    CommandLineInput = [str(pa.BinaryDir + "micromorphic/MFDI")]
    CommandLineInput.extend(["--mesh_file", MeshFile])
    CommandLineInput.extend(["--field_result_file", " "])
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
    CommandLineInput.extend(["-tau", str(tau)])
    CommandLineInput.extend(["-sigma", str(sigma)])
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
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])
    CommandLineInput.extend(["--InclusionSpacing", str(InclusionSpacing)])
    CommandLineInput.extend(["-i", str(Fung_increments)])

    processes = []
    for i in range(0,len(LengthScales)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
        CommandLineInput[34] = str(eta*LengthScales[i]**2)
        CommandLineInput[42] = str(kappa*LengthScales[i]**2)
        CommandLineInput[48] = str(nu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunMicromorphicIsotropic():

    CommandLineInput = [str(pa.BinaryDir + "micromorphic/MIDI")]
    CommandLineInput.extend(["--mesh_file", MeshFile])
    CommandLineInput.extend(["--field_result_file", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-eta", str(eta)])
    CommandLineInput.extend(["-nu", str(nu)])
    CommandLineInput.extend(["-kappa", str(kappa)])
    CommandLineInput.extend(["-tau", str(tau)])
    CommandLineInput.extend(["-sigma", str(sigma)])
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
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])
    CommandLineInput.extend(["--InclusionSpacing", str(InclusionSpacing)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])

    processes = []
    for i in range(0,len(LengthScales)):
        CommandLineInput[4] = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
        CommandLineInput[24] = str(eta*LengthScales[i]**2)
        CommandLineInput[32] = str(kappa*LengthScales[i]**2)
        CommandLineInput[38] = str(nu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    pa.ProcessBarrier(processes)


def RunAffineFung():

    CommandLineInput = [str(pa.BinaryDir + "affine/AFDI")]
    CommandLineInput.extend(["--mesh_file", MeshFile])
    CommandLineInput.extend(["--field_result_file", str(ResultDir + "affine_Fung_result.vtk")])
    CommandLineInput.extend(["-a", str(a)]) 
    CommandLineInput.extend(["-A1", str(A1)])
    CommandLineInput.extend(["-A2", str(A2)])
    CommandLineInput.extend(["-A3", str(A3)])
    CommandLineInput.extend(["-A4", str(A4)])
    CommandLineInput.extend(["-A5", str(A5)])
    CommandLineInput.extend(["-A6", str(A6)])
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])
    CommandLineInput.extend(["--InclusionSpacing", str(InclusionSpacing)])
    CommandLineInput.extend(["-i", str(Fung_increments)])

    subprocess.run(CommandLineInput)


def RunAffineIsotropic():

    CommandLineInput = [str(pa.BinaryDir + "affine/AIDI")]
    CommandLineInput.extend(["--mesh_file", MeshFile])
    CommandLineInput.extend(["--field_result_file", str(ResultDir + "affine_isotropic_result.vtk")])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(u_r)])
    CommandLineInput.extend(["--InclusionSpacing", str(InclusionSpacing)])
    CommandLineInput.extend(["-i", str(isotropic_increments)])

    subprocess.run(CommandLineInput)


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
