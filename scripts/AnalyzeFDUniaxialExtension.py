import AuxFuncs as af
from MicromorphicFungFDUniaxialExtension import ResultDirectory, strains, kappa
import matplotlib.pyplot as plt
from numpy import gradient, sqrt, log

def GetTraction(filename, stress_name, traction_list):
    stress = af.GetVTKArray(filename, stress_name)
    traction_list.append(af.GetSquareEdgeBoundaryIntegral(nodes, stress, 1))
    return None

def Elasticity1D(eps, mu, Lambda):
    return 2.*mu*eps + Lambda*eps

# Mesh is identical for all results
nodes = af.GetVTKArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")

affine_exists = af.CheckExistence("../../affine/results/Fung_Uniaxial_Extension_Result_0.vtk")

Fung_micromorphic_Cauchy_tractions = [[], []]
Fung_micromorphic_PK1_tractions = [[], []]
Fung_affine_Cauchy_tractions = []
Fung_affine_PK1_tractions = []

for i in range(0, len(strains)):
    # Data for sigma = 0
    filename = str(ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
    GetTraction(filename, "sigma0", Fung_micromorphic_Cauchy_tractions[0])
    GetTraction(filename, "P0", Fung_micromorphic_PK1_tractions[0])

    # Data for nonzero sigma
    filename = str(ResultDirectory + "Fung_FD_micromorphic_result_" \
                  + str(i + len(strains)) + ".vtk")
    GetTraction(filename, "sigma0", Fung_micromorphic_Cauchy_tractions[1])
    GetTraction(filename, "P0", Fung_micromorphic_PK1_tractions[1])

    # Data for the affine case if it exists
    if affine_exists:
        filename = str("../../affine/results/Fung_Uniaxial_Extension_Result_" + str(i) + ".vtk")
        GetTraction(filename, "sigma0", Fung_affine_Cauchy_tractions)
        GetTraction(filename, "P0", Fung_affine_PK1_tractions)

strains = [0] + strains
stretches = [sqrt(2.*strain+1.) for strain in strains]

Fung_micromorphic_Cauchy_tractions = [([0] + stress_list) for stress_list in Fung_micromorphic_Cauchy_tractions]
Fung_micromorphic_PK1_tractions = [([0] + stress_list) for stress_list in Fung_micromorphic_PK1_tractions]
dstretches = gradient(stretches, edge_order=2)
dFung_micromorphic_PK1_tractions = [gradient(tractions, edge_order=2) for tractions in Fung_micromorphic_PK1_tractions]
micromorphic_E_tangent = [(dtractions/dstretches) for dtractions in dFung_micromorphic_PK1_tractions]

if affine_exists:
    Fung_affine_Cauchy_tractions = [0] + Fung_affine_Cauchy_tractions
    Fung_affine_PK1_tractions = [0] + Fung_affine_PK1_tractions
    dFung_affine_PK1_tractions = gradient(Fung_affine_PK1_tractions, edge_order=2)
    affine_E_tangent = dFung_affine_PK1_tractions / dstretches

# Stress-strain curves for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(strains, Fung_micromorphic_Cauchy_tractions[0], color="navy", marker="o", 
             label="Micromorphic Fung", linewidth=af.LineWidth, markersize=af.MarkerSize+1)
    # plt.plot(strains, Fung_micromorphic_Cauchy_tractions[1], color="mediumpurple", marker="s", 
    #          label=r"Micromorphic Fung, $\sigma > 0$", linewidth=af.LineWidth, markersize=af.MarkerSize)

    if affine_exists:
        plt.plot(strains,  Fung_affine_Cauchy_tractions, color="royalblue", marker="^",
                    label="Affine Fung", linewidth=af.LineWidth, markersize=af.MarkerSize-1)
    
    plt.plot(strains,  [Elasticity1D(eps, kappa, 0.) for eps in strains], color="black", 
             linewidth=af.LineWidth, linestyle="dashed", label="Linear Elasticity")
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
    plt.plot(Fung_micromorphic_PK1_tractions[0][1:], micromorphic_E_tangent[0][1:], color="navy", marker="o",
            linewidth=af.LineWidth, markersize=af.MarkerSize+1, label=r"Micromorphic Fung, $\sigma = 0$")
    plt.plot(Fung_micromorphic_PK1_tractions[0][1:], micromorphic_E_tangent[1][1:], color="mediumpurple", marker="s",
            linewidth=af.LineWidth, markersize=af.MarkerSize, label=r"Micromorphic Fung, $\sigma > 0$")
    
    if affine_exists:
        plt.plot(Fung_affine_PK1_tractions[1:], affine_E_tangent[1:], color="royalblue", marker="^",
                    linewidth=af.LineWidth, markersize=af.MarkerSize-1, label="Affine Fung")

    # Bottom slope triangle
    x_start = 1.5e1
    x_end = 3.*x_start
    y_start = 1.3e2
    y_end = 5.*y_start
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    slope = (log(y_end) - log(y_start)) / (log(x_end) - log(x_start))
    plt.text(1.8*x_start, 1.35*y_start, f"{slope:.1f}", fontsize=20)

    # Top slope triangle
    x_start = 2e2
    x_end = 3.*x_start
    y_start = 1.2e4
    y_end = 3.*y_start
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    slope = (log(y_end) - log(y_start)) / (log(x_end) - log(x_start))
    plt.text(1.05*x_start, 1.6*y_start, f"{slope:.1f}", fontsize=20)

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
