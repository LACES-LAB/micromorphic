import paths
import analysis.aux as aa
import matplotlib.pyplot as plt

NE = aa.GetCSVFile(aa.ResultDir + "MoMS/Fung_MoMS_NE.csv")
h = [1./ne for ne in NE]

Eringen_error = aa.GetCSVFile(aa.ResultDir + "MoMS/Fung_Eringen_MoMS_error_convergence.csv")
physical_error = aa.GetCSVFile(aa.ResultDir + "MoMS/Fung_physical_MoMS_error_convergence.csv")

aa.CreateDirectory(aa.PlotDir)

fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(h, Eringen_error, color="navy", marker="8", linewidth=aa.LineWidth+1, 
             markersize=aa.MarkerSize+2, label="Eringen")
    plt.plot(h, physical_error, color="slateblue", marker="^", linewidth=aa.LineWidth+1, 
             markersize=aa.MarkerSize+2, label="Physical")
    plt.plot([6e-2, 5e-3], [5e-7, (25./6)*1e-10], color="black", linewidth=aa.LineWidth, linestyle="dashed")
    plt.legend(fontsize=aa.FontSize)
    plt.text(0.03, 1e-7, r"$h^3$", fontsize=20)
    plt.gca().invert_xaxis()
    plt.xscale("log")
    plt.xticks([4e-2, 2e-2, 1e-2], [4e-2, 2e-2, 1e-2], fontsize=aa.FontSize)
    plt.xlabel(r"Mesh Size, $h$ (m)", fontsize=aa.FontSize)
    plt.yscale("log")
    plt.yticks(fontsize=aa.FontSize)
    plt.ylabel("Error", fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "MoMS_error_convergence.png", dpi=300)
    plt.close(fig1)
