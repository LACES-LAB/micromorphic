import AuxiliaryFunctions as af
import matplotlib.pyplot as plt
from mesh.CrackMesh import CrackTipMeshSize
import problems.ElasticCrack as ec
import problems.MicromorphicCrack as mc

# Run the elastic and micromorphic crack problem
ec.main()
mc.main()

# These arrays contain the maximum yy stress component at the crack tip
ElasticStress, MicromorphicStress = [], []

for i in range(0, len(CrackTipMeshSize)):
    ElasticFilename = ec.ResultDir + "elastic_result_" + str(i) + ".vtk"
    ElasticStress.append(max(af.GetVTKArray(ElasticFilename, "sigma")[:,4])/mc.E)
    MicromorphicFilename = mc.ResultDir + "micromorphic_result_" + str(i) + ".vtk"
    MicromorphicStress.append(max(af.GetVTKArray(MicromorphicFilename, "sigma")[:,4])/mc.E)

fig1 = plt.figure()
if fig1:
    plt.plot(CrackTipMeshSize, ElasticStress, color="royalblue", marker="^", 
                markersize=af.MarkerSize, linewidth=af.LineWidth, label="Elastic")
    plt.plot(CrackTipMeshSize, MicromorphicStress, color="mediumpurple", marker="s", 
                markersize=af.MarkerSize, linewidth=af.LineWidth,label="Micromorphic")
    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel("Mesh Size at Crack Tip (m)", fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylabel("$\\sigma_{yy} / E$", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "CrackTipStress.png", dpi=300)
    plt.close(fig1)
