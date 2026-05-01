import AuxFuncs as af
from MicromorphicFungFDUniaxialExtension import ResultDirectory, strains, mu, Lambda
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

def GetStress(filename, stress_list, stress_name):
    stress = af.GetArray(filename, stress_name)
    stress_list.append(af.GetSquareEdgeBoundaryIntegral(nodes, stress, 1))
    return None

def Elasticity1D(eps, mu, Lambda):
    return 2.*mu*eps + Lambda*eps

# Mesh is identical for all results
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")

# Does the affine file exist?
affine_filename = "../../TotalLagrangianIntegrators/results/Fung_Uniaxial_Extension_Result_0.vtk"
affine_file_path = Path(affine_filename)

Fung_micromorphic_Cauchy_stresses = [[], []]
Fung_micromorphic_PK1_stresses = [[], []]
Fung_affine_Cauchy_stresses = []
Fung_affine_PK1_stresses = []

for i in range(0, len(strains)):
    # Data for sigma = 0
    filename = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
    GetStress(filename, Fung_micromorphic_Cauchy_stresses[0], "sigma0")
    GetStress(filename, Fung_micromorphic_PK1_stresses[0], "P0")

    # Data for nonzero sigma
    filename = str(ResultDirectory + "Fung_FD_micromorphic_result_" \
                  + str(i + len(strains)) + ".vtk")
    GetStress(filename, Fung_micromorphic_Cauchy_stresses[1], "sigma0")
    GetStress(filename, Fung_micromorphic_PK1_stresses[1], "P0")

    # Data for the affine case if it exists
    if affine_file_path.is_file():
        filename = str("../../TotalLagrangianIntegrators/results/" \
                       "Fung_Uniaxial_Extension_Result_" + str(i) + ".vtk")
        GetStress(filename, Fung_affine_Cauchy_stresses, "sigma0")
        GetStress(filename, Fung_affine_PK1_stresses, "P0")

strains = [0] + strains
stretches = [np.sqrt(2.*strain+1.) for strain in strains]

Fung_micromorphic_Cauchy_stresses = [([0] + stress_list) for stress_list in Fung_micromorphic_Cauchy_stresses]
Fung_micromorphic_PK1_stresses = [([0] + stress_list) for stress_list in Fung_micromorphic_PK1_stresses]
dstretches = np.gradient(stretches, edge_order=2)
dFung_micromorphic_PK1_stresses = [np.gradient(stresses, edge_order=2) for stresses in Fung_micromorphic_PK1_stresses]
micromorphic_E_tangent = [(dstresses/dstretches) for dstresses in dFung_micromorphic_PK1_stresses]

if affine_file_path.is_file():
    Fung_affine_Cauchy_stresses = [0] + Fung_affine_Cauchy_stresses
    Fung_affine_PK1_stresses = [0] + Fung_affine_PK1_stresses
    dFung_affine_PK1_stresses = np.gradient(Fung_affine_PK1_stresses, edge_order=2)
    affine_E_tangent = dFung_affine_PK1_stresses / dstretches

# Stress-strain curves for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(strains, Fung_micromorphic_Cauchy_stresses[0], color="navy", marker="o", 
             label=r"Micromorphic Fung, $\sigma = 0$", linewidth=af.LineWidth, markersize=af.MarkerSize+1)
    plt.plot(strains, Fung_micromorphic_Cauchy_stresses[1], color="mediumpurple", marker="s", 
             label=r"Micromorphic Fung, $\sigma > 0$", linewidth=af.LineWidth, markersize=af.MarkerSize)
    
    if affine_file_path.is_file():
        plt.plot(strains,  Fung_affine_Cauchy_stresses, color="royalblue", marker="^",
                    label="Affine Fung", linewidth=af.LineWidth, markersize=af.MarkerSize-1)
    
    plt.plot(strains,  [Elasticity1D(eps, mu, Lambda) for eps in strains], color="black", 
             linewidth=af.LineWidth, linestyle="dashed", label="Elasticity")
    plt.legend(fontsize=af.FontSize)
    plt.xlabel("Green-Lagrange Strain", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Cauchy Stress (Pa)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "StressStrainComparison.png", dpi=300)
    plt.close(fig1)

# Tangent moduli for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.plot(Fung_micromorphic_PK1_stresses[0][1:], micromorphic_E_tangent[0][1:], color="navy", marker="o",
            linewidth=af.LineWidth, markersize=af.MarkerSize+1, label=r"Micromorphic Fung, $\sigma = 0$")
    plt.plot(Fung_micromorphic_PK1_stresses[0][1:], micromorphic_E_tangent[1][1:], color="mediumpurple", marker="s",
            linewidth=af.LineWidth, markersize=af.MarkerSize, label=r"Micromorphic Fung, $\sigma > 0$")
    
    if affine_file_path.is_file():
        plt.plot(Fung_affine_PK1_stresses[1:], affine_E_tangent[1:], color="royalblue", marker="^",
                    linewidth=af.LineWidth, markersize=af.MarkerSize-1, label="Affine Fung")

    # Bottom slope triangle
    x_start = 1e2
    x_end = 3.*x_start
    y_start = 5e2
    y_end = 5.*y_start
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(2.*x_start, 1.5*y_start, f"{(np.log(y_end) - np.log(y_start)) \
                / (np.log(x_end) - np.log(x_start)):.1f}", fontsize=20)

    # Top slope triangle
    x_start = 1e2
    x_end = 3.*x_start
    y_start = 2e3
    y_end = 3.*y_start
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.text(1.1*x_start, 1.6*y_start, f"{(np.log(y_end) - np.log(y_start)) \
                / (np.log(x_end) - np.log(x_start)):.1f}", fontsize=20)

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
