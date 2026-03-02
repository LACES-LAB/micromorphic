import matplotlib.pyplot as plt
import AuxFuncs as af
from MicromorphicFDSizeEffects import E, u_eq, T_eq
from MicromorphicFDSizeEffects import SizeRatios, ResultDirectory

# Mesh is identical for all results
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")

# Compute ratio of force to equivalent for applied displacement BC
Voigt_bound_data = []
avg_trac, avg_dub_trac = [], []
for i in range(0, len(SizeRatios)):
    FileName = str(ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk")
    s0 = af.GetArray(FileName, "s0")
    s3 = af.GetArray(FileName, "s3")
    T_avg = af.GetSquareBoundaryNormalTraction(nodes, s0, s3)
    avg_trac.append(T_avg)
    avg_dub_trac.append(float(af.GetSquareEdgeTangentDoubleTraction(nodes, af.GetArray(FileName, "m0"))))
    Voigt_bound_data.append((T_avg/(u_eq + (u_eq**2)/2.))/(2.*E)) # Use last value of u_avg

print("Average tractions:")
for t in avg_trac: # Print traction values
    print(f"{t:.3f},", end=" ")
print("\nAverage double tractions:")
for adt in avg_dub_trac: # Print double traction values
    print(f"{adt:.3f},", end=" ")
print()

# Compute ratio of displacement to equivalent for applied force BC
Reuss_bound_data = []
for i in range(0, len(SizeRatios)):
    FileName = str(ResultDirectory + "FD_micromorphic_result_" + str(i+len(SizeRatios)) + ".vtk")
    u = af.GetArray(FileName, "u")
    u_avg = af.GetSquareBoundaryAvgDisp(nodes, u)
    Reuss_bound_data.append((T_eq/(u_avg + (u_avg**2)/2.))/(2.*E))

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
    plt.savefig(af.PlotDirectory + "UniaxialExtensionSizeEffectBounds.png", dpi=300)
    plt.close(fig1)
