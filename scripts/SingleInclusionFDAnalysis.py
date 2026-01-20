import numpy as np
import matplotlib.pyplot as plt 
import AuxFuncs as af

r_inc = 0.001
u_r_mag = 0.32*r_inc

micromorphic_result_filename = "../results/FiniteDeformation/single_inclusion_micromorphic_result.vtk"
elastic_result_filename = "../results/FiniteDeformation/single_inclusion_elastic_result.vtk"

nodes = af.GetArray(micromorphic_result_filename, "nodes")
r = af.ConvertNodesToPolarCoordinates(nodes)[:,0]

u_micromorphic = af.GetArray(micromorphic_result_filename, "u")
u_r_micromorphic = np.abs(af.GetRadialProjection(nodes, u_micromorphic))

u_elastic = af.GetArray(elastic_result_filename, "u")
u_r_elastic = np.abs(af.GetRadialProjection(nodes, u_elastic))

fig1 = plt.figure()
if fig1:
    plt.scatter(r/r_inc, u_r_micromorphic/r_inc, color="royalblue", label="Micromorphic Elasticity")
    plt.scatter(r/r_inc, u_r_elastic/r_inc, color="mediumpurple", label="Linear Elasticity")
    plt.legend(fontsize=af.FontSize, loc="lower left")
    plt.xscale("log")
    #plt.xlim([1., 20.])
    plt.xlabel("$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([1e-4, 4e-1])
    plt.ylabel("$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig("../results/Plots/SingleInclusionDisplacementsFD.png", dpi=300)
    plt.close(fig1)
