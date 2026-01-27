import numpy as np
import matplotlib.pyplot as plt 
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius
from MicromorphicSingleInclusionFD import ResultDirectory, LengthScales, batch

# Fit data out to FitFactor*LengthScale
FitFactor = 4.

# Mesh data
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(nodes)[:,0]

RadialDisplacements, C = [], []
for i in range(0,len(LengthScales)):
    filename = ResultDirectory + "FD_micromorphic_result_" + str(int(batch*len(LengthScales)+i)) + ".vtk"
    u = af.GetArray(filename, "u")
    u_r = np.abs(af.GetRadialProjection(nodes,u))
    RadialDisplacements.append(u_r)
    FitBounds = [InclusionRadius, InclusionRadius+FitFactor*LengthScales[i]]
    C.append(float((af.FitRegion(af.ElasticFunc, r, u_r, FitBounds))[1]))

fig1 = plt.figure()
if fig1:
    for i in range(0,len(LengthScales)):
        plt.scatter(r/InclusionRadius, RadialDisplacements[i]/InclusionRadius, s=2)
    #plt.plot([1., 1000.], [0.32, af.ElasticFunc(1000.,0.32,0.52)], color="black", linewidth=2, 
    #         linestyle="dashed", label=r"$n=0.52$")
    #plt.legend(fontsize=af.FontSize)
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


fig2 = plt.figure()
if fig2:
    for i in range(0,len(LengthScales)):
        plt.scatter(r/InclusionRadius, RadialDisplacements[i]/InclusionRadius, s=2)
    plt.plot([1., 10.], [0.32, af.ElasticFunc(10.,0.32,0.52)], color="black", linewidth=2, 
             linestyle="dashed", label=r"$n=0.52$")
    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([4e-2, 4e-1])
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
