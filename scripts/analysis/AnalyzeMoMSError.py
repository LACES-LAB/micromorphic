import AuxiliaryFunctions as af
import matplotlib.pyplot as plt
from numpy import log

NE = af.GetCSVFile(af.ResultDir + "MoMS/Fung_MoMS_NE.csv")
h = [1./ne for ne in NE]
error = af.GetCSVFile(af.ResultDir + "MoMS/Fung_MoMS_error_convergence.csv")

fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(h, error, color="royalblue", marker='8', linewidth=af.LineWidth+1, markersize=af.MarkerSize+2)
    
    # Convergence slope triangle
    x_start = 1.15*h[2]
    x_end = 1.15*h[1]
    y_start = 0.7*error[1]
    y_end = 0.7*error[2]
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_end, y_start], color="black", linewidth=af.LineWidth)
    slope = (log(error[2]) - log(error[1])) / (log(h[1]) - log(h[2])) 
    plt.text(x_end*0.97, y_end*1.2, f"{slope:.2f}", fontsize=20)

    plt.gca().invert_xaxis()
    plt.xscale("log")
    plt.xticks([4e-2, 2e-2, 1e-2], [4e-2, 2e-2, 1e-2], fontsize=af.FontSize)
    plt.xlabel(r"Mesh Size, $h$ (m)", fontsize=af.FontSize)
    plt.yscale("log")
    plt.yticks(fontsize=af.FontSize)
    plt.ylabel("Error", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "MoMS_error_convergence.png", dpi=300)
