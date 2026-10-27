import paths
import analysis.aux as aa
from problems.UniaxialExtension import ResultDir, E_xx, kappa
import matplotlib.pyplot as plt
from numpy import gradient, sqrt, log, argsort

# Fm = Fung micromorphic, Fa = Fung affine

affine_exists = aa.CheckExistence(ResultDir + "affine_Fung_result_0.vtk")

aa.CreateDirectory(aa.PlotDir)

Fm_Cauchy_tractions = [[], []]
Fm_PK1_tractions = [[], []]
Fa_Cauchy_tractions = []
Fa_PK1_tractions = []

for i in range(0, len(E_xx)):
    # Data for sigma = 0
    filename = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
    aa.AppendTraction(filename, "sigma0", 2, Fm_Cauchy_tractions[0])
    aa.AppendTraction(filename, "P0", 2, Fm_PK1_tractions[0])

    # Data for nonzero sigma
    filename = str(ResultDir + "micromorphic_Fung_result_" \
                  + str(i + len(E_xx)) + ".vtk")
    aa.AppendTraction(filename, "sigma0", 2, Fm_Cauchy_tractions[1])
    aa.AppendTraction(filename, "P0", 2, Fm_PK1_tractions[1])

    # Data for the affine case if it exists
    if affine_exists:
        filename = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        aa.AppendTraction(filename, "sigma0", 2, Fa_Cauchy_tractions)
        aa.AppendTraction(filename, "P0", 2, Fa_PK1_tractions)

E_xx = [0.] + E_xx
stretches = [sqrt(2.*strain+1.) for strain in E_xx]

Fm_Cauchy_tractions = [([0.] + stress_list) for stress_list in Fm_Cauchy_tractions]
Fm_PK1_tractions = [([0.] + stress_list) for stress_list in Fm_PK1_tractions]
dstretches = gradient(stretches, edge_order=2)
dFm_PK1_tractions = [gradient(tractions, edge_order=2) for tractions in Fm_PK1_tractions]
micromorphic_E_tangent = [(dtractions/dstretches) for dtractions in dFm_PK1_tractions]

im_free_energy_data = aa.GetCSVFile(ResultDir + "micromorphic_isotropic_free_energy.csv")
im_free_energy_indices = argsort(im_free_energy_data[:,0]) 

Fm_free_energy_data = aa.GetCSVFile(ResultDir + "micromorphic_Fung_free_energy.csv")
Fm_free_energy_indices = argsort(Fm_free_energy_data[:,0])

if affine_exists:
    Fa_Cauchy_tractions = [0.] + Fa_Cauchy_tractions
    Fa_PK1_tractions = [0.] + Fa_PK1_tractions
    dFa_PK1_tractions = gradient(Fa_PK1_tractions, edge_order=2)
    affine_E_tangent = dFa_PK1_tractions / dstretches

    Fa_free_energy_data = aa.GetCSVFile(ResultDir + "affine_Fung_free_energy.csv")
    Fa_free_energy_indices = argsort(Fa_free_energy_data[:,0])

# Stress-strain curves for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(E_xx,  [2.*kappa*eps for eps in E_xx], color="black", 
             linewidth=aa.LineWidth, linestyle="dashed", label="Linear Elasticity")
    plt.plot(E_xx, Fm_Cauchy_tractions[0], color="rebeccapurple", marker="o", 
             label="Micromorphic Fung", linewidth=aa.LineWidth+1, markersize=aa.MarkerSize+2)
    plt.plot(E_xx, Fm_Cauchy_tractions[1], color="mediumpurple", marker="s", 
             label=r"Micromorphic Fung, $\sigma > 0$", linewidth=aa.LineWidth, markersize=aa.MarkerSize)
    if affine_exists:
        plt.plot(E_xx,  Fa_Cauchy_tractions, color="plum", marker="^",
                    label="Affine Fung", linewidth=aa.LineWidth-1, markersize=aa.MarkerSize-2)

    plt.legend(fontsize=aa.FontSize)
    plt.xlabel("Green-Lagrange Strain", fontsize=aa.FontSize)
    plt.xticks(fontsize=aa.FontSize)
    plt.ylabel("Cauchy Stress (Pa)", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "UniaxialStressStrainComparison.png", dpi=300)
    plt.close(fig1)

# Tangent moduli for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.plot(Fm_PK1_tractions[0][1:], micromorphic_E_tangent[0][1:], color="navy", marker="o",
            linewidth=aa.LineWidth, markersize=aa.MarkerSize+1, label=r"Micromorphic Fung, $\sigma = 0$")
    plt.plot(Fm_PK1_tractions[0][1:], micromorphic_E_tangent[1][1:], color="mediumpurple", marker="s",
            linewidth=aa.LineWidth, markersize=aa.MarkerSize, label=r"Micromorphic Fung, $\sigma > 0$")
    
    if affine_exists:
        plt.plot(Fa_PK1_tractions[1:], affine_E_tangent[1:], color="royalblue", marker="^",
                    linewidth=aa.LineWidth, markersize=aa.MarkerSize-1, label="Affine Fung")

    # Bottom slope triangle
    x_start = 1e5
    x_end = 5.*x_start
    y_start = 1.8e6
    y_end = 6.*y_start
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    slope = (log(y_end) - log(y_start)) / (log(x_end) - log(x_start))
    plt.text(2.5*x_start, 1.35*y_start, f"{slope:.1f}", fontsize=20)

    plt.legend(fontsize=aa.FontSize)
    plt.xscale("log")
    plt.xlabel("PK1 Stress (Pa)", fontsize=aa.FontSize)
    plt.xticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylabel("Tangent Modulus (Pa)", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "UniaxialFungMicromorphicTangentModulus.png", dpi=300)
    plt.close(fig2)

# Helmholtz free energy for each of the uniaxial extension problems
fig3 = plt.figure(figsize=[8,4])
if fig3:
    plt.plot(E_xx[1:], im_free_energy_data[im_free_energy_indices,1], label="Isotropic Micromorphic",
             linewidth=aa.LineWidth, marker="d", markersize=aa.MarkerSize, color="firebrick")
    plt.plot(E_xx[1:], Fm_free_energy_data[Fm_free_energy_indices,1], label="Micromorphic Fung",
             linewidth=aa.LineWidth+1, marker="s", markersize=aa.MarkerSize+1, color="navy")

    if affine_exists:
        plt.plot(E_xx[1:], Fa_free_energy_data[Fa_free_energy_indices,1], label="Affine Fung",
                 linewidth=aa.LineWidth-1, marker="o", markersize=aa.MarkerSize-1, color="darkorange")

    plt.legend(fontsize=aa.FontSize)
    plt.xlabel(r"Green-Lagrange Strain $E_{11}$", fontsize=aa.FontSize)
    plt.xticks(fontsize=aa.FontSize)
    plt.xscale("log")
    plt.ylabel("Helmholtz Free Energy (kJ)", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "UniaxialHelmholtzEnergy.png", dpi=300)
    plt.close(fig3)
