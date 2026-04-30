import AuxFuncs as af
from MicromorphicFungFDUniaxialExtension import ResultDirectory, strains, mu, Lambda
import matplotlib.pyplot as plt
import numpy as np

def GetStress(filename, stress_list, stress_name="sigma0"):
    stress = af.GetArray(filename, stress_name)
    stress_list.append(af.GetSquareEdgeBoundaryIntegral(nodes, stress, 1))
    return None

def Elasticity1D(eps, mu, Lambda):
    return 2.*mu*eps + Lambda*eps

# Mesh is identical for all results
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")

Fung_Cauchy_stresses = [[], []]
Fung_PK1_stresses = [[], []]
for i in range(0, len(strains)):
    GetStress(str(ResultDirectory + "Fung_FD_micromorphic_result_" + \
                  str(i) + ".vtk"), Fung_Cauchy_stresses[0])
    GetStress(str(ResultDirectory + "Fung_FD_micromorphic_result_" + \
                  str(i + len(strains)) + ".vtk"), Fung_Cauchy_stresses[1])
    GetStress(str(ResultDirectory + "Fung_FD_micromorphic_result_" + \
                  str(i) + ".vtk"), Fung_PK1_stresses[0], stress_name="P0")
    GetStress(str(ResultDirectory + "Fung_FD_micromorphic_result_" + \
                  str(i + len(strains)) + ".vtk"), Fung_PK1_stresses[1], stress_name="P0")

strains = [0] + strains
stretches = [np.sqrt(2.*strain+1.) for strain in strains]

Fung_Cauchy_stresses = [([0] + stress_list) for stress_list in Fung_Cauchy_stresses]
Fung_PK1_stresses = [([0] + stress_list) for stress_list in Fung_PK1_stresses]
elasticity_stresses = [Elasticity1D(eps, mu, Lambda) for eps in strains]

dstretches = np.gradient(stretches)
dFung_PK1_stresses = [np.gradient(stresses) for stresses in Fung_PK1_stresses]
E_tangent = [(sigma_grad/dstretches) for sigma_grad in dFung_PK1_stresses]

fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(strains, Fung_Cauchy_stresses[0], color="royalblue", marker="o", 
             label=r"Fung, $\sigma = 0$", linewidth=af.LineWidth, markersize=af.MarkerSize)
    plt.plot(strains, Fung_Cauchy_stresses[1], color="mediumpurple", marker="s", 
             label=r"Fung, $\sigma > 0$", linewidth=af.LineWidth, markersize=af.MarkerSize)
    plt.plot(strains, elasticity_stresses , color="black", linewidth=af.LineWidth, 
             linestyle="dashed", label="Elasticity")
    plt.legend(fontsize=af.FontSize)
    plt.xlabel("Green-Lagrange Strain", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Cauchy Stress (Pa)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "FungVsIsotropicMicromorphicStressStrain.png", dpi=300)
    plt.close(fig1)

fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.plot(Fung_PK1_stresses[0][1:], E_tangent[0][1:], color="royalblue", marker="o",
            linewidth=af.LineWidth, markersize=af.MarkerSize, label=r"Fung, $\sigma = 0$")
    plt.plot(Fung_PK1_stresses[0][1:], E_tangent[1][1:], color="mediumpurple", marker="s",
            linewidth=af.LineWidth, markersize=af.MarkerSize, label=r"Fung, $\sigma > 0$")
    
    # Bottom slope triangle
    x_start = 1e2
    x_end = 3.*x_start
    y_start = 5e2
    y_end = 5.*y_start
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(2.*x_start, 1.5*y_start, f"{(np.log(y_end) - np.log(y_start))/(np.log(x_end) - np.log(x_start)):.1f}", fontsize=20)

    # Top slope triangle
    x_start = 1e2
    x_end = 3.*x_start
    y_start = 2e3
    y_end = 3.*y_start
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.text(1.1*x_start, 1.6*y_start, f"{(np.log(y_end) - np.log(y_start))/(np.log(x_end) - np.log(x_start)):.1f}", fontsize=20)

    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel("PK1 Stress (Pa)", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylabel("Tangent Modulus (Pa)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "FungMicromorphicTangentModulus.png", dpi=300)
    plt.close(fig2)
