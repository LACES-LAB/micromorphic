import AuxiliaryFunctions as af
import matplotlib.pyplot as plt
from pathlib import Path

NE = af.GetCSVFile(af.ResultDir + "MoMS/Fung_MoMS_NE.csv")
h = [1./ne for ne in NE]

Eringen_error = af.GetCSVFile(af.ResultDir + "MoMS/Fung_Eringen_MoMS_error_convergence.csv")
physical_error = af.GetCSVFile(af.ResultDir + "MoMS/Fung_physical_MoMS_error_convergence.csv")

PlotPath = Path(af.PlotDir)
PlotPath.mkdir(parents=True, exist_ok=True)

fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(h, Eringen_error, color="royalblue", marker="8", linewidth=af.LineWidth+1, 
             markersize=af.MarkerSize+2, label="Eringen")
    plt.plot(h, physical_error, color="firebrick", marker="^", linewidth=af.LineWidth+1, 
             markersize=af.MarkerSize+2, label="Physical")
    plt.plot([6e-2, 5e-3], [5e-7, (25./6)*1e-10], color="black", linewidth=af.LineWidth, linestyle="dashed")
    plt.legend(fontsize=af.FontSize)
    plt.text(0.03, 1e-7, r"$h^3$", fontsize=20)
    plt.gca().invert_xaxis()
    plt.xscale("log")
    plt.xticks([4e-2, 2e-2, 1e-2], [4e-2, 2e-2, 1e-2], fontsize=af.FontSize)
    plt.xlabel(r"Mesh Size, $h$ (m)", fontsize=af.FontSize)
    plt.yscale("log")
    plt.yticks(fontsize=af.FontSize)
    plt.ylabel("Error", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "MoMS_error_convergence.png", dpi=300)
