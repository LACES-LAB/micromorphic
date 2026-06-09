import AuxFuncs as af
import matplotlib.pyplot as plt
from numpy import log

NE = af.PopulateListFromFile("../results/MoMS/Fung_MoMS_NE.txt")
h = [1./ne for ne in NE]
error = af.PopulateListFromFile("../results/MoMS/Fung_MoMS_error_convergence.txt")

fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(h, error, color="firebrick", marker='d', linewidth=af.LineWidth, markersize=af.MarkerSize)
    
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
    plt.xticks(fontsize=af.FontSize)
    plt.xlabel(r"Mesh Edge Size, $h$ (m)", fontsize=af.FontSize)
    plt.yscale("log")
    plt.yticks(fontsize=af.FontSize)
    plt.ylabel("Error", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "MoMS_error_convergence.png", dpi=300)
