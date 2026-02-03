import subprocess
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius, MeshFile2

# Result files 0-9 (batch = 1) correspond to kappa = mu and eta = Lambda
# Result files 10-19 (batch = 2) correspond to kappa = 2.*mu and eta = 2.*Lambda
# Result files 20-29 (batch = 3) correspond to kappa = 3.*mu and eta = 2.*Lambda
# Result files 30-39 (batch = 4) correspond to kappa = mu/2. and eta = Lambda/2.
# Result files 40-49 (batch = 5) correspond to kappa = mu*3./8. and eta = Lambda*3./8.

batch = 1
Executable = "../build/MicromorphicSingleInclusionFD"
ResultDirectory = "../results/SingleInclusion/"
LengthScales = [InclusionRadius*i/5. for i in range(1,11)]
E = 5.6e6
nu = 0.4
mu = af.ComputeMu(E,nu)
Lambda = af.ComputeLambda(E,nu)

def main():

    CommandLineInput = [Executable]
    CommandLineInput.extend(["--MeshFile", MeshFile2])
    CommandLineInput.extend(["--ResultDirectory", ResultDirectory])
    CommandLineInput.extend(["--index", " "])
    CommandLineInput.extend(["-lambda", str(Lambda)])
    CommandLineInput.extend(["-mu", str(mu)])
    CommandLineInput.extend(["-eta", str(Lambda)])
    CommandLineInput.extend(["-nu", "0."])
    CommandLineInput.extend(["-kappa", str(mu)])
    CommandLineInput.extend(["-tau", "0."])
    CommandLineInput.extend(["-sigma", "0."])
    CommandLineInput.extend(["-tau1", "0."])
    CommandLineInput.extend(["-tau2", "0."])
    CommandLineInput.extend(["-tau3", str(Lambda*LengthScales[0]**2)])
    CommandLineInput.extend(["-tau4", "0."])
    CommandLineInput.extend(["-tau5", "0."])
    CommandLineInput.extend(["-tau6", "0."])
    CommandLineInput.extend(["-tau7", str(mu*LengthScales[0]**2)])
    CommandLineInput.extend(["-tau8", "0."])
    CommandLineInput.extend(["-tau9", "0."])
    CommandLineInput.extend(["-tau10", "0."])
    CommandLineInput.extend(["-tau11", "0."])
    CommandLineInput.extend(["--InclusionRadius", str(InclusionRadius)])
    CommandLineInput.extend(["--RadialDisplacement", str(-0.32*InclusionRadius)])

    if batch != 0:
        if batch == 1:
            CommandLineInput[12] = str(2.*Lambda)
            CommandLineInput[16] = str(2.*mu)
        elif batch == 2:
            CommandLineInput[12] = str(3.*Lambda)
            CommandLineInput[16] = str(3.*mu)
        elif batch == 3:
            CommandLineInput[12] = str(Lambda/2.)
            CommandLineInput[16] = str(mu/2.)
        elif batch == 4:
            CommandLineInput[12] = str(Lambda*3./8.)
            CommandLineInput[16] = str(mu*3./8.)
        else:
            raise NotImplementedError("batch value invalid")
    
    processes = []
    for i in range(0,len(LengthScales)):
        CommandLineInput[6] = str(int(batch*len(LengthScales))+i)
        CommandLineInput[26] = str(Lambda*LengthScales[i]**2)
        CommandLineInput[34] = str(mu*LengthScales[i]**2)
        process = subprocess.Popen(CommandLineInput)
        processes.append(process)

    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

if __name__ == "__main__":
    main()
