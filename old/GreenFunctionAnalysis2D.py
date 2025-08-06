import matplotlib.pyplot as plt 
import AuxFuncs as af
from MicromorphicGreenFunction2D import ResultDirectory

# Data plotted is from radial slice in +x direction
RadialSlice = 4.0

# NOTE: elastic and micromorphic problems must be run on the same mesh
Nodes = af.GetArray(ResultDirectory + "elastic_result.vtk", "nodes")
PolarNodes = af.ConvertNodesToPolarCoordinates(Nodes)
SliceIndices = af.GetIndiciesInSlice(PolarNodes, RadialSlice)

ElasticDisplacements = af.GetArray(ResultDirectory + "elastic_result.vtk", "u")
MicromorphicDisplacements = []
for ii in range(0,4):
    MicromorphicDisplacements.append(af.GetArray(ResultDirectory + "micromorphic_2D_result_" + str(ii) + ".vtk", "u"))

fig1 = plt.figure()
if fig1:
    plt.scatter(PolarNodes[SliceIndices,0], ElasticDisplacements[SliceIndices,0], 
                s=2*af.MarkerSize, color="royalblue", label="Elastic")
    plt.scatter(PolarNodes[SliceIndices,0], MicromorphicDisplacements[0][SliceIndices,0], 
                s=2*af.MarkerSize, color="forestgreen", label="$l=1e-4$")
    plt.scatter(PolarNodes[SliceIndices,0], MicromorphicDisplacements[1][SliceIndices,0], 
                s=2*af.MarkerSize, color="mediumpurple" , label="$l=1e-3$")
    plt.scatter(PolarNodes[SliceIndices,0], MicromorphicDisplacements[2][SliceIndices,0], 
                s=2*af.MarkerSize, color="firebrick", label="$l=1e-2$")
    plt.scatter(PolarNodes[SliceIndices,0], MicromorphicDisplacements[3][SliceIndices,0], 
                s=2*af.MarkerSize, color="peru", label="$l=1e-1$")
    plt.legend(loc="upper right", fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel("Distance From Point Force", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylim([0., 0.0032])
    plt.ylabel("Displacement", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "GreenFunctionDisplacements2D.png", dpi=300)
    plt.close(fig1)
