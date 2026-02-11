import subprocess
import AuxFuncs as af
from UnitSquareMesh import NumberOfElements
from time import sleep

ResultDirectory = "../results/UniaxialExtension/"
Executable = "../build/MicromorphicUniaxialExtensionPA" # Switch between global and PA
E = 1e6
nu = 0.05
LengthScale = 2e-2

mu = af.ComputeMu(E, nu)
Lambda = af.ComputeLambda(E, nu)
b1 = 0.
b2 = 2.*mu
b3 = 0.
g1 = 0.
g2 = 0.
A1 = 0.
A2 = 0.
A3 = 0.
A4 = 0.
A5 = 0.
A8 = 0.
A10 = mu*LengthScale**2
A11 = 0.
A13 = 0.
A14 = 0.
A15 = 0.

EqForce = 1e3
BoundaryMicroDispGrad = EqForce / E # Material props approach E on boundary

CommandLineInput = [Executable]
CommandLineInput.extend(["--MeshFile", " "])
CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
CommandLineInput.extend(["--index", " "])
CommandLineInput.extend(["-lambda", str(Lambda)])
CommandLineInput.extend(["-mu", str(mu)])
CommandLineInput.extend(["-b1", str(b1)])
CommandLineInput.extend(["-b2", str(b2)])
CommandLineInput.extend(["-b3", str(b3)])
CommandLineInput.extend(["-g1", str(g1)])
CommandLineInput.extend(["-g2", str(g2)])
CommandLineInput.extend(["-A1", str(A1)])
CommandLineInput.extend(["-A2", str(A2)])
CommandLineInput.extend(["-A3", str(A3)])
CommandLineInput.extend(["-A4", str(A4)])
CommandLineInput.extend(["-A5", str(A5)])
CommandLineInput.extend(["-A8", str(A8)])
CommandLineInput.extend(["-A10", str(A10)])
CommandLineInput.extend(["-A11", str(A11)])
CommandLineInput.extend(["-A13", str(A13)])
CommandLineInput.extend(["-A14", str(A14)])
CommandLineInput.extend(["-A15", str(A15)])
CommandLineInput.extend(["--BoundaryConditionType", "0"]) # Use force boundary condition
CommandLineInput.extend(["--uBoundaryCondition", str(EqForce)])
CommandLineInput.extend(["--phiBoundaryCondition", str(BoundaryMicroDispGrad)])

for ii in range(0, len(NumberOfElements)):

    CommandLineInput[2] = str("../meshes/UnitSquare_" + str(ii) + ".msh")
    CommandLineInput[6] = str(ii)

    _ = subprocess.run(CommandLineInput)
    sleep(4) # Delay to allow file system to write to disk

    print(f"[{int(100.*(ii+1.) / len(NumberOfElements))}%] Complete")
