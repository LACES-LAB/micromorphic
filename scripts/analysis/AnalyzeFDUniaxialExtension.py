import AuxiliaryFunctions as af
from problems.MicromorphicFungFDUniaxialExtension import ResultDir, strains, kappa
import matplotlib.pyplot as plt
from numpy import gradient, sqrt, log, argsort
 
# Fm = Fung micromorphic, Fa = Fung affine

affine_exists = af.CheckExistence("../../affine/results/Fung_Uniaxial_Extension_Result_0.vtk")

Fm_Cauchy_tractions = [[], []]
Fm_PK1_tractions = [[], []]
Fa_Cauchy_tractions = []
Fa_PK1_tractions = []

for i in range(0, len(strains)):
    # Data for sigma = 0
    filename = str(ResultDir + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
    af.AppendTraction(filename, "sigma0", 2, Fm_Cauchy_tractions[0])
    af.AppendTraction(filename, "P0", 2, Fm_PK1_tractions[0])

    # Data for nonzero sigma
    filename = str(ResultDir + "Fung_FD_micromorphic_result_" \
                  + str(i + len(strains)) + ".vtk")
    af.AppendTraction(filename, "sigma0", 2, Fm_Cauchy_tractions[1])
    af.AppendTraction(filename, "P0", 2, Fm_PK1_tractions[1])

    # Data for the affine case if it exists
    if affine_exists:
        filename = str("../../affine/results/Fung_Uniaxial_Extension_Result_" + str(i) + ".vtk")
        af.AppendTraction(filename, "sigma0", 2, Fa_Cauchy_tractions)
        af.AppendTraction(filename, "P0", 2, Fa_PK1_tractions)

strains = [0] + strains
stretches = [sqrt(2.*strain+1.) for strain in strains]

Fm_Cauchy_tractions = [([0] + stress_list) for stress_list in Fm_Cauchy_tractions]
Fm_PK1_tractions = [([0] + stress_list) for stress_list in Fm_PK1_tractions]
dstretches = gradient(stretches, edge_order=2)
dFm_PK1_tractions = [gradient(tractions, edge_order=2) for tractions in Fm_PK1_tractions]
micromorphic_E_tangent = [(dtractions/dstretches) for dtractions in dFm_PK1_tractions]

im_free_energy_data = af.GetCSVFile(ResultDir + "isotropic_free_energy.csv")
im_free_energy_indices = argsort(im_free_energy_data[:,0]) 

Fm_free_energy_data = af.GetCSVFile(ResultDir + "Fung_free_energy.csv")
Fm_free_energy_indices = argsort(Fm_free_energy_data[:,0])

im_solve_time_data = af.GetCSVFile(ResultDir + "isotropic_solve_time.csv")
im_solve_time_indices = argsort(im_solve_time_data[:,0]) 

Fm_solve_time_data = af.GetCSVFile(ResultDir + "Fung_solve_time.csv")
Fm_solve_time_indices = argsort(Fm_solve_time_data[:,0])

if affine_exists:
    Fa_Cauchy_tractions = [0] + Fa_Cauchy_tractions
    Fa_PK1_tractions = [0] + Fa_PK1_tractions
    dFa_PK1_tractions = gradient(Fa_PK1_tractions, edge_order=2)
    affine_E_tangent = dFa_PK1_tractions / dstretches

    Fa_free_energy_data = af.GetCSVFile("../../affine/results/Fung_free_energy.csv")
    Fa_free_energy_indices = argsort(Fa_free_energy_data[:,0])

    Fa_solve_time_data = af.GetCSVFile("../../affine/results/Fung_solve_time.csv")
    Fa_solve_time_indices = argsort(Fa_solve_time_data[:,0])


# Stress-strain curves for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(strains, Fm_Cauchy_tractions[0], color="navy", marker="o", 
             label="Micromorphic Fung", linewidth=af.LineWidth, markersize=af.MarkerSize+1)
    # plt.plot(strains, Fm_Cauchy_tractions[1], color="mediumpurple", marker="s", 
    #          label=r"Micromorphic Fung, $\sigma > 0$", linewidth=af.LineWidth, markersize=af.MarkerSize)

    if affine_exists:
        plt.plot(strains,  Fa_Cauchy_tractions, color="royalblue", marker="^",
                    label="Affine Fung", linewidth=af.LineWidth, markersize=af.MarkerSize-1)
    
    plt.plot(strains,  [2.*kappa*eps for eps in strains], color="black", 
             linewidth=af.LineWidth, linestyle="dashed", label="Linear Elasticity")
    plt.legend(fontsize=af.FontSize)
    plt.xlabel("Green-Lagrange Strain", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Cauchy Stress (Pa)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "UniaxialStressStrainComparison.png", dpi=300)
    plt.close(fig1)

# Tangent moduli for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.plot(Fm_PK1_tractions[0][1:], micromorphic_E_tangent[0][1:], color="navy", marker="o",
            linewidth=af.LineWidth, markersize=af.MarkerSize+1, label=r"Micromorphic Fung, $\sigma = 0$")
    plt.plot(Fm_PK1_tractions[0][1:], micromorphic_E_tangent[1][1:], color="mediumpurple", marker="s",
            linewidth=af.LineWidth, markersize=af.MarkerSize, label=r"Micromorphic Fung, $\sigma > 0$")
    
    if affine_exists:
        plt.plot(Fa_PK1_tractions[1:], affine_E_tangent[1:], color="royalblue", marker="^",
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
    plt.savefig(af.PlotDir + "UniaxialFungMicromorphicTangentModulus.png", dpi=300)
    plt.close(fig2)

# Helmholtz free energy for each of the uniaxial extension problems
fig3 = plt.figure(figsize=[8,4])
if fig3:
    plt.plot(strains, im_free_energy_data[im_free_energy_indices,1], label="Isotropic Micromorphic",
             linewidth=af.LineWidth, marker="d", markersize=af.MarkerSize, color="rebeccapurple")
    plt.plot(strains, Fm_free_energy_data[Fm_free_energy_indices,1], label="Micromorphic Fung",
             linewidth=af.LineWidth+1, marker="s", markersize=af.MarkerSize+1, color="navy")

    if affine_exists:
        plt.plot(strains, Fa_free_energy_data[Fa_free_energy_indices,1], label="Affine Fung",
                 linewidth=af.LineWidth-1, marker="o", markersize=af.MarkerSize-1, color="mediumpurple")

    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"Green-Lagrange Strain $E_{11}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.xscale("log")
    plt.ylabel("Helmholtz Free Energy (kJ)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "UniaxialHelmholtzEnergy.png", dpi=300)
    plt.close(fig3)

# Solve time for each of the uniaxial extension problems
fig4 = plt.figure(figsize=[8,4])
if fig4:
    plt.plot(strains, im_solve_time_data[im_solve_time_indices,1], label="Isotropic Micromorphic",
             linewidth=af.LineWidth, marker="d", markersize=af.MarkerSize, color="rebeccapurple")
    plt.plot(strains, Fm_solve_time_data[Fm_solve_time_indices,1], label="Micromorphic Fung",
             linewidth=af.LineWidth, marker="s", markersize=af.MarkerSize, color="navy")

    if affine_exists:
        plt.plot(strains, Fa_solve_time_data[Fa_solve_time_indices,1], label="Affine Fung",
                 linewidth=af.LineWidth, marker="o", markersize=af.MarkerSize, color="mediumpurple")

    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"Green-Lagrange Strain $E_{11}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Solve Time (s)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "UniaxialSolveTime.png", dpi=300)
    plt.close(fig4)
