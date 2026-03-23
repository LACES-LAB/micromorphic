import numpy as np
import matplotlib.pyplot as plt 
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius
from MicromorphicFungFDSingleInclusion import ResultDirectory, LengthScales

# Mesh data
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(nodes)[:,0]

# Isotropic data
Isotropic_u_r = []
for i in range(0,len(LengthScales)):
    filename = ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk"
    u = af.GetArray(filename, "u")
    u_r = np.abs(af.GetRadialProjection(nodes,u))
    Isotropic_u_r.append(u_r)

# Fung data
Fung_u_r = []
for i in range(0,len(LengthScales)):
    filename = ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk"
    u = af.GetArray(filename, "u")
    u_r = np.abs(af.GetRadialProjection(nodes,u))
    Fung_u_r.append(u_r)

ls_idx = 0
fig1 = plt.figure(figsize=[8.25,4.5])
if fig1:
    plt.scatter(r/InclusionRadius, Isotropic_u_r[ls_idx]/InclusionRadius, 
                s=6, label="Isotropic", color="royalblue")
    plt.scatter(r/InclusionRadius, Fung_u_r[ls_idx]/InclusionRadius, 
                s=6, label="Fung", color="mediumpurple")
    plt.plot([1., 10.], [0.32, af.ElasticFunc(10.,0.32,1)], color="black", linewidth=2, 
             linestyle="dashed", label="Linear Elasticity")
    
    # Nonlocal slope triangle
    x2_start = 1.1e0
    y2_start = 1.1*af.ElasticFunc(x2_start, 0.32, 0.52)
    x2_end = 2.2e0
    y2_end = 1.1*af.ElasticFunc(x2_end, 0.32, 0.52)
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
    plt.ylim([4e-2, 4e-1])
    plt.ylabel(r"$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig("../results/Plots/IsotropicVsFungMicromorphicDisplacements.png", dpi=300)
    plt.close(fig1)
