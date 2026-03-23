import AuxFuncs as af
from MicromorphicFungFDUniaxialExtension import ResultDirectory, strains
import matplotlib.pyplot as plt

# Mesh is identical for all results
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")

Fung_stress, Isotropic_stress = [], []
for i in range(0,len(strains)):
    FungFileName = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
    Fung_s0 = af.GetArray(FungFileName, "sigma0")
    Fung_stress.append(af.GetSquareEdgeBoundaryIntegral(nodes, Fung_s0, 1))

    IsotropicFileName = str(ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk")
    Isotropic_s0 = af.GetArray(IsotropicFileName, "sigma0")
    Isotropic_stress.append(af.GetSquareEdgeBoundaryIntegral(nodes, Isotropic_s0, 1))

fig1 = plt.figure()
if fig1:
    plt.plot(strains, Fung_stress, color="navy", marker="o", label="Fung",
                linewidth=af.LineWidth, markersize=af.MarkerSize)
    plt.plot(strains, Isotropic_stress, color="royalblue", marker="^", label="Isotropic",
                linewidth=af.LineWidth, markersize=af.MarkerSize)
    plt.legend(fontsize=af.FontSize)
    plt.xlabel("Strain", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Stress (Pa)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "FungVsIsotropicStressStrain.png", dpi=300)
    plt.close(fig1)
