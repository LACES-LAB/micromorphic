import AuxiliaryFunctions as af
import matplotlib.pyplot as plt
from meshes.CrackMesh import CrackTipMeshSize
from problems.Crack import ResultDir, kappa

# Maximum yy stress component at the crack tip
ElasticStress, MicromorphicStress = [], []

for i in range(0, len(CrackTipMeshSize)):
    ElasticFilename = ResultDir + "affine_isotropic_result_" + str(i) + ".vtk"
    ElasticStress.append(max(af.GetVTKArray(ElasticFilename, "sigma3"))/kappa)
    MicromorphicFilename = ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk"
    MicromorphicStress.append(max(af.GetVTKArray(MicromorphicFilename, "sigma3"))/kappa)

fig1 = plt.figure()
if fig1:
    plt.plot(CrackTipMeshSize, ElasticStress, color="royalblue", marker="^", 
                markersize=af.MarkerSize, linewidth=af.LineWidth, label="Affine")
    plt.plot(CrackTipMeshSize, MicromorphicStress, color="mediumpurple", marker="s", 
                markersize=af.MarkerSize, linewidth=af.LineWidth,label="Micromorphic")
    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel("Mesh Size at Crack Tip (m)", fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylabel(r"$\sigma_{yy} / \mu$", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "CrackTipStress.png", dpi=300)
    plt.close(fig1)
