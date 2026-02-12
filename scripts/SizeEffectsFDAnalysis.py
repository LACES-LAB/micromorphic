import matplotlib.pyplot as plt
import AuxFuncs as af
from MicromorphicSizeEffectsFD import u_eq, f_eq, E
from MicromorphicSizeEffectsFD import SizeRatios, ResultDirectory

nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")

Reuss_bound_data = []
# Compute ratio of displacement to equivalent for applied force BC
for i in range(0, len(SizeRatios)):
    FileName = str(ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk")
    u_sim = max(af.GetArray(FileName, "u")[:,0])
    Reuss_bound_data.append((f_eq/(u_sim + (u_sim**2)/2.))/(2.*E))

Voigt_bound_data = []
# Compute ratio of force to equivalent for applied displacement BC
for i in range(0, len(SizeRatios)):
    FileName = str(ResultDirectory + "FD_micromorphic_result_" + str(i+len(SizeRatios)) + ".vtk")
    s0 = af.GetArray(FileName, "s0")
    f_sim = af.GetSquareRightEdgeTraction(nodes, s0)
    Voigt_bound_data.append((f_sim/(1.+u_eq)/(u_eq + (u_eq**2)/2.))/(2.*E))

fig1 = plt.figure() # Convergence of Voigt and Reuss bounds
if fig1:
    plt.plot(SizeRatios, Voigt_bound_data, color="firebrick", 
                label="Voigt Bound", marker="s", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot(SizeRatios, Reuss_bound_data, color="mediumpurple", 
                label="Reuss Bound", marker="o", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel("$L/l_s$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("$E/E_0$", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "UniaxialExtensionSizeEffectBounds.png", dpi=300)
    plt.close(fig1)
