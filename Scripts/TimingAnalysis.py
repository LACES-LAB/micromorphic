import AuxFuncs as af
import matplotlib.pyplot as plt
from MicromorphicTiming import ResultDirectory

DOF = af.PopulateListFromFile(ResultDirectory + "DOF.txt")
Serial_PA_Results = af.PopulateListFromFile(ResultDirectory + "Serial_PA_results.txt")
CUDA_PA_Results = af.PopulateListFromFile(ResultDirectory + "CUDA_PA_results.txt")
UMFPACK_Results = af.PopulateListFromFile(ResultDirectory + "UMFPACK_results.txt")

Serial_PA_SpeedUp = [UMFPACK_Results[ii]/Serial_PA_Results[ii] for ii in range(0, len(DOF))]
CUDA_PA_SpeedUp = [UMFPACK_Results[ii]/CUDA_PA_Results[ii] for ii in range(0, len(DOF))]

fig1 = plt.figure()
if fig1:
    plt.plot(DOF, Serial_PA_SpeedUp, marker="^", color="royalblue", label="Serial Partial Assembly", 
                markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot(DOF, CUDA_PA_SpeedUp, marker="s", color="mediumpurple", label="CUDA Partial Assembly",
                markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.legend(loc="upper left", fontsize=af.FontSize)
    plt.xscale("log")
    plt.xticks(fontsize=af.FontSize)
    plt.xlabel("Degrees of Freedom (DOF)", fontsize=af.FontSize)
    plt.ylabel("Speed Up", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "PA_SpeedUp.png", dpi=300)
    plt.close(fig1)
