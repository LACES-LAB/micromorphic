import paths
import analysis.aux as aa
from problems.SizeEffects import mu, u_eq, T_eq, SizeRatios, ResultDir
import matplotlib.pyplot as plt

# Mesh is identical for all results
nodes = aa.GetVTKArray(ResultDir + "micromorphic_isotropic_result_0.vtk", "nodes")

Voigt_bound_data = [] # Compute ratio of force to equivalent for applied displacement BC

for i in range(0, len(SizeRatios)):
    FileName = str(ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk")
    T_avg = aa.GetEdgeBoundaryIntegral(nodes, aa.GetVTKArray(FileName, "sigma0"), 2)
    Voigt_bound_data.append((abs(T_avg)/(abs(u_eq) + (u_eq**2)/2.))/(4.*mu))

Reuss_bound_data = [] # Compute ratio of displacement to equivalent for applied force BC

for i in range(0, len(SizeRatios)):
    FileName = str(ResultDir + "micromorphic_isotropic_result_" + str(i+len(SizeRatios)) + ".vtk")
    u_avg = aa.GetEdgeBoundaryIntegral(nodes, aa.GetVTKArray(FileName, "u")[:,0], 2)
    Reuss_bound_data.append((abs(T_eq)/(abs(u_avg) + (u_avg**2)/2.))/(4.*mu))

aa.CreateDirectory(aa.PlotDir)

fig1 = plt.figure(figsize=(8,4)) # Convergence of Voigt and Reuss bounds
if fig1:
    plt.plot([SizeRatios[0], SizeRatios[-1]], [1., 1.], color="black", linestyle="dashed",
             linewidth=aa.LineWidth)
    plt.plot(SizeRatios, Voigt_bound_data, color="teal", 
                label="Voigt Bound", marker="o", markersize=aa.MarkerSize, linewidth=aa.LineWidth)
    plt.plot(SizeRatios, Reuss_bound_data, color="seagreen", 
                label="Reuss Bound", marker="d", markersize=aa.MarkerSize-1, linewidth=aa.LineWidth)
    plt.legend(fontsize=aa.FontSize)
    plt.xscale("log")
    plt.xlabel("$L/l_s$", fontsize=aa.FontSize)
    plt.xticks(fontsize=aa.FontSize)
    plt.ylabel("$E/E_0$", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "SizeEffectBounds.png", dpi=300)
    plt.close(fig1)
