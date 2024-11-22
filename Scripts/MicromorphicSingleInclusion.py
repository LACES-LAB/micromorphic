import subprocess
import AuxFuncs as af

# Executable file location and directory to save results
Executable = "../build/MicromorphicSingleInclusion"
ResultDirectory = "../Results/SingleInclusion/"
MeshFile = "../Meshes/SingleInclusionFarField.msh"

# Material Properties
E = 1e6
Nu = 0.45
Mu = af.ComputeMu(E, Nu)
Lambda = af.ComputeLambda(E, Nu)
b1 = Mu
b2 = Lambda
c1 = [(Mu*(-7./8. + ii/8.)) for ii in range(0,15)]
c2 = [(Lambda*(-7./8. + ii/8.)) for ii in range(0,15)]

# Inclusion size and boundary conditions (either force or displacement must be 0.)
# Negative value means contraction
InclusionRadius = 0.001
ContractionPercent = 3. # Changed from 10. after LANL suggestion
RadialDisplacement = -InclusionRadius*ContractionPercent/100.
RadialForce = 0.

# Array of length scales 
LengthScale = [0.1*InclusionRadius, 0.28*InclusionRadius, InclusionRadius]

def main():

    # Create command line input 
    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--SaveNumber", " "])
    CommandLineInput.extend(["-l", str(Lambda)])
    CommandLineInput.extend(["-m", str(Mu)])
    CommandLineInput.extend(["-A1", " "])
    CommandLineInput.extend(["-A2", " "])
    CommandLineInput.extend(["-b1", str(b1)])
    CommandLineInput.extend(["-b2", str(b2)])
    CommandLineInput.extend(["-c1", " "])
    CommandLineInput.extend(["-c2", " "])
    CommandLineInput.extend(["-ri", str(InclusionRadius)])
    CommandLineInput.extend(["-d", str(RadialDisplacement)])
    CommandLineInput.extend(["-f", str(RadialForce)])

    for ii in range(0, len(c1)):
        for jj in range(0, len(LengthScale)):

            # Update command line input for length-scale-dependent parameters
            CommandLineInput[6] = str(len(LengthScale)*ii + jj)
            CommandLineInput[12] = str(LengthScale[jj]**2 * Mu)
            CommandLineInput[14] = str(LengthScale[jj]**2 * Lambda)
            CommandLineInput[20] = str(c1[ii])
            CommandLineInput[22] = str(c2[ii])

            # Run MFEM code
            _ = subprocess.run(CommandLineInput)

            # Create tensor objects from scalar component values
            Filename = ResultDirectory + "micromorphic_result_" \
                        + str(len(LengthScale)*ii + jj) + ".vtk"
            af.Create3DTensorFrom2DComponents(Filename, "phi")
            af.Create3DTensorFrom2DComponents(Filename, "eps", zz=True, nu=Nu)
            af.Create3DTensorFrom2DComponents(Filename, "e", zz=True, nu=Nu)
            
            print(f"[{int(100.*(len(LengthScale)*ii + jj + 1.) / 
                          (len(c1)*len(LengthScale)))}%] Complete")

if __name__ == "__main__":
    main()
