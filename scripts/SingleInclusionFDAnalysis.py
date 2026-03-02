import numpy as np
import matplotlib.pyplot as plt 
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius
from MicromorphicFDSingleInclusion import ResultDirectory, LengthScales, batch

# Fit data out to FitFactor*LengthScale
FitFactor = 4.

# Which batch to pull data from
b = batch[4]

# Mesh data
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(nodes)[:,0]

RadialDisplacements, C = [], []
for i in range(0,len(LengthScales)):
    filename = ResultDirectory + "FD_micromorphic_result_" + str(int(b*len(LengthScales)+i)) + ".vtk"
    u = af.GetArray(filename, "u")
    u_r = np.abs(af.GetRadialProjection(nodes,u))
    RadialDisplacements.append(u_r)
    FitBounds = [InclusionRadius, InclusionRadius+FitFactor*LengthScales[i]]
    C.append(float((af.FitRegion(af.ElasticFunc, r, u_r, FitBounds))[1]))

fig1 = plt.figure()
if fig1:
    for i in range(0,len(LengthScales)):
        plt.scatter(r/InclusionRadius, RadialDisplacements[i]/InclusionRadius, s=2)
    
    x3_start = 1e1
    x3_end = 10.*x3_start
    y3_start = 3e-3
    y3_end = 10.*y3_start
    plt.plot([x3_start, x3_start], [y3_start, y3_end], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_start, y3_start], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_end, y3_start], color="black", linewidth=af.LineWidth)
    plt.text(x3_start*1.3, y3_start*1.6, "-1.0", fontsize=20)
    
    plt.xscale("log")
    plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([1e-4, 4e-1])
    plt.ylabel(r"$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig("../results/Plots/SingleInclusionFDDisplacements.png", dpi=300)
    plt.close(fig1)

fig2 = plt.figure(figsize=[8.25,4.5])
if fig2:
    for i in range(0,len(LengthScales)):
        plt.scatter(r/InclusionRadius, RadialDisplacements[i]/InclusionRadius, s=2)
    plt.plot([1., 10.], [0.32, af.ElasticFunc(10.,0.32,1)], color="black", linewidth=2, 
             linestyle="dashed", label=r"Linear Elasticity")
    
    # Nonlocal slope triangle
    x2_start = 1.1e0
    y2_start = 1.04*af.ElasticFunc(x2_start, 0.32, 0.52)
    x2_end = 2.2e0
    y2_end = 1.04*af.ElasticFunc(x2_end, 0.32, 0.52)
    plt.plot([x2_end, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_start], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.text(x2_start*1.5, y2_start*0.85, "-0.52", fontsize=20)

    # Elastic slope triangle
    x3_start = 3.9e0
    x3_end = 1.65*x3_start
    y3_start = 4.5e-2
    y3_end = 1.65*y3_start
    plt.plot([x3_start, x3_start], [y3_start, y3_end], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_start, y3_start], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_end, y3_start], color="black", linewidth=af.LineWidth)
    plt.text(x3_start*1.04, y3_start*1.08, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([4.2e-2, 3.4e-1])
    plt.ylabel(r"$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig("../results/Plots/ZoomedSingleInclusionFDDisplacements.png", dpi=300)
    plt.close(fig2)

fig3 = plt.figure()
if fig3:
    plt.plot([l/InclusionRadius for l in LengthScales], C, marker="s", linewidth=3, 
                color="royalblue", markersize=af.MarkerSize)
    plt.xlabel(r"Normalized Length Scale $(l/r_{inc})$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel(r"Best-Fit Exponent $(n)$", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig("../results/Plots/SingleInclusioFDExponents.png", dpi=300)
    plt.close(fig3)
