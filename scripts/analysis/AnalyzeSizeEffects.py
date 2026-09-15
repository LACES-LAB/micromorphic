import matplotlib.pyplot as plt
import AuxiliaryFunctions as af
from problems.SizeEffects import mu, u_eq, T_eq, SizeRatios, ResultDir
from pathlib import Path

E = 2.*mu

# Mesh is identical for all results
nodes = af.GetVTKArray(ResultDir + "micromorphic_isotropic_result_0.vtk", "nodes")

Voigt_bound_data = [] # Compute ratio of force to equivalent for applied displacement BC

for i in range(0, len(SizeRatios)):
    FileName = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
    T_avg = af.GetEdgeBoundaryIntegral(nodes, af.GetVTKArray(FileName, "sigma0"), 2)
    Voigt_bound_data.append((abs(T_avg)/(abs(u_eq) + (u_eq**2)/2.))/(2.*E))

Reuss_bound_data = [] # Compute ratio of displacement to equivalent for applied force BC

for i in range(0, len(SizeRatios)):
    FileName = str(ResultDir + "micromorphic_isotropic_result_" + str(i+len(SizeRatios)) + ".vtk")
    u_avg = af.GetEdgeBoundaryIntegral(nodes, af.GetVTKArray(FileName, "u")[:,0], 2)
    Reuss_bound_data.append((abs(T_eq)/(abs(u_avg) + (u_avg**2)/2.))/(2.*E))

PlotPath = Path(af.PlotDir)
PlotPath.mkdir(parents=True, exist_ok=True)

fig1 = plt.figure() # Convergence of Voigt and Reuss bounds
if fig1:
    plt.plot([SizeRatios[0], SizeRatios[-1]], [1., 1.], color="black", linestyle="dashed",
             linewidth=af.LineWidth)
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
    plt.savefig(af.PlotDir + "SizeEffectBounds.png", dpi=300)
    plt.close(fig1)
