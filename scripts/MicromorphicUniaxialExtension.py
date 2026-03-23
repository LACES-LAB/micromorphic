import AuxFuncs as af
import subprocess

ResultDirectory = "../results/UniaxialExtension/"

# Material properties
E = 1e6
nu = 0.
LengthScale = 1e-2
mu = af.ComputeMu(E, nu)
Lambda = af.ComputeLambda(E, nu)
b2 = mu
A10 = mu*LengthScale**2

# Boundary condition information
displacement = 0.001
force = 1e3
phi = displacement

def main():

    CommandLineInput = ["../build/MicromorphicUniaxialExtension"]
    CommandLineInput.extend(["--MeshFile", "../meshes/Square_8.msh"])
    CommandLineInput.extend(["--ResultFile", str(ResultDirectory + "micromorphic_result_0.vtk")])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-b1", "0."])
    CommandLineInput.extend(["-b2", str(b2)])
    CommandLineInput.extend(["-b3", "0."])
    CommandLineInput.extend(["-g1", "0."])
    CommandLineInput.extend(["-g2", "0."])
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
    CommandLineInput.extend(["--BCType", "0"])
    CommandLineInput.extend(["--Displacement", str(displacement)])
    CommandLineInput.extend(["--Force", str(force)])
    CommandLineInput.extend(["--MicroDisplacementGradient", str(phi)])

    # Displacement boundary condition global assembly run
    _ = subprocess.run(CommandLineInput)

    # Force boundary condition global assembly run
    CommandLineInput[4] = str(ResultDirectory + "micromorphic_result_1.vtk")
    CommandLineInput[42] = "1"
    _ = subprocess.run(CommandLineInput)

    # Displacement boundary condition partial assembly run
    CommandLineInput[0] = "../build/MicromorphicPAUniaxialExtension"
    CommandLineInput[4] = str(ResultDirectory + "PA_micromorphic_result_0.vtk")
    CommandLineInput[42] = "0"
    _ = subprocess.run(CommandLineInput)
    
    # Force boundary condition partial assembly run 
    CommandLineInput[4] = str(ResultDirectory + "PA_micromorphic_result_1.vtk")
    CommandLineInput[42] = "1"
    _ = subprocess.run(CommandLineInput)

if __name__ == "__main__":
    main()
