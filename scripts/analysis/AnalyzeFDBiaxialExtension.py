import AuxiliaryFunctions as af
from problems.MicromorphicFungFDBiaxialExtension import ResultDir, kappa, E11, E22
import matplotlib.pyplot as plt
from numpy import argsort, zeros, logspace, log10, linspace
from numpy.polynomial import Polynomial

# Fm = Fung micromorphic, Fa = Fung affine

affine_exists = af.CheckExistence("../../affine/results/BiaxialExtension/Fung_Biaxial_Result_0.vtk")

Fm_tractions = [[], []] # right xx, top yy
Fa_tractions = [[], []] # right xx, top yy

for i in range(0, len(E11)):
    filename = str(ResultDir + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
    af.AppendTraction(filename, "sigma0", 2, Fm_tractions[0])
    af.AppendTraction(filename, "sigma3", 3, Fm_tractions[1])

    if affine_exists:
        filename = str("../../affine/results/BiaxialExtension/Fung_Biaxial_Result_" + str(i) + ".vtk")
        af.AppendTraction(filename, "sigma0", 2, Fa_tractions[0])
        af.AppendTraction(filename, "sigma3", 3, Fa_tractions[1])

im_free_energy_data = af.GetCSVFile(ResultDir + "isotropic_free_energy.csv")
im_free_energy_indices = argsort(im_free_energy_data[:,0]) 

Fm_free_energy_data = af.GetCSVFile(ResultDir + "Fung_free_energy.csv")
Fm_free_energy_indices = argsort(Fm_free_energy_data[:,0])

im_solve_time_data = af.GetCSVFile(ResultDir + "isotropic_solve_time.csv")
im_solve_time_indices = argsort(im_solve_time_data[:,0]) 

Fm_solve_time_data = af.GetCSVFile(ResultDir + "Fung_solve_time.csv")
Fm_solve_time_indices = argsort(Fm_solve_time_data[:,0])

if affine_exists:
    Fa_free_energy_data = af.GetCSVFile("../../affine/results/BiaxialExtension/Fung_free_energy.csv")
    Fa_free_energy_indices = argsort(Fa_free_energy_data[:,0])

    Fa_solve_time_data = af.GetCSVFile("../../affine/results/BiaxialExtension/Fung_solve_time.csv")
    Fa_solve_time_indices = argsort(Fa_solve_time_data[:,0])


SunSacksData1 = af.GetCSVFile(ResultDir + "SunSacksData1.csv")
SunSacksData2 = af.GetCSVFile(ResultDir + "SunSacksData2.csv")

target_stresses = logspace(log10(8.), log10(900.), num=30)
strain_pairs = zeros((target_stresses.size, 2))

for i in range(0, target_stresses.size):

    min_stress_diff = 10.
    for j in range(0, SunSacksData1.shape[0]):
        stress_diff = abs(SunSacksData1[j,1] - target_stresses[i])
        if stress_diff < min_stress_diff:
            min_stress_diff = stress_diff 
            idx1 = j
            
    strain_pairs[i,0] = SunSacksData1[idx1,0]

    min_stress_diff = 10.
    for k in range(0, SunSacksData2.shape[0]):
        stress_diff = abs(SunSacksData2[k,1] - target_stresses[i])
        if stress_diff < min_stress_diff:
            min_stress_diff = stress_diff 
            idx2 = k

    strain_pairs[i,1] = SunSacksData2[idx2,0]

lin_approx = Polynomial.fit(strain_pairs[:,0], strain_pairs[:,1], deg=1)
coefficients = lin_approx.convert().coef
approx_E11 = linspace(0.04, 0.14, 10)
approx_E22 = lin_approx(approx_E11)

# Stress-strain curves for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(([0.] + E11), ([0.] + Fm_tractions[0]), color="navy", marker="o", linewidth=af.LineWidth,
             label=r"Micromorphic Fung $\sigma_{11}$", markersize=af.MarkerSize+1)
    plt.plot(([0.] + E22), ([0.] + Fm_tractions[1]), color="royalblue", marker="d", linewidth=af.LineWidth,
             label=r"Micromorphic Fung $\sigma_{22}$", markersize=af.MarkerSize+1)
    
    plt.scatter(SunSacksData1[:,0], 1000.*SunSacksData1[:,1], s=4*af.MarkerSize, color="limegreen")
    plt.scatter(SunSacksData2[:,0], 1000.*SunSacksData2[:,1], s=4*af.MarkerSize, color="forestgreen")
    
    if affine_exists:
        plt.plot(([0.] + E11), ([0.] + Fa_tractions[0]), color="rebeccapurple", marker="s", linewidth=af.LineWidth,
                 label=r"Affine Fung $\sigma_{11}$", markersize=af.MarkerSize-1)
        plt.plot(([0.] + E22), ([0.] + Fa_tractions[1]), color="mediumpurple", marker="^", linewidth=af.LineWidth,
                 label=r"Affine Fung $\sigma_{22}$", markersize=af.MarkerSize-1)
    
    #plt.plot(strains,  [2.*kappa*eps for eps in strains], color="black", 
    #         linewidth=af.LineWidth, linestyle="dashed", label="Linear Elasticity")
    plt.legend(fontsize=af.FontSize)
    plt.xlabel("Green-Lagrange Strain", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Cauchy Stress (Pa)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "BiaxialStressStrainComparison.png", dpi=300)
    plt.close(fig1)

# Helmholtz energy for each of the biaxial extension problem variations
fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.plot(E11, im_free_energy_data[im_free_energy_indices,2], label="Isotropic Micromorphic",
             linewidth=af.LineWidth, marker="d", markersize=af.MarkerSize, color="rebeccapurple")
    plt.plot(E11, Fm_free_energy_data[Fm_free_energy_indices,2], label="Micromorphic Fung",
             linewidth=af.LineWidth+1, marker="s", markersize=af.MarkerSize+1, color="navy")

    if affine_exists:
        plt.plot(E11, Fa_free_energy_data[Fa_free_energy_indices,2], label="Affine Fung",
                 linewidth=af.LineWidth-1, marker="o", markersize=af.MarkerSize-1, color="mediumpurple")

    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"Green-Lagrange Strain $E_{11}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.xscale("log")
    plt.ylabel("Helmholtz Free Energy (kJ)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "BiaxialHelmholtzEnergy.png", dpi=300)
    plt.close(fig2)

# Solve time for each of the biaxial extension problems
fig3 = plt.figure(figsize=[8,4])
if fig3:
    plt.plot(E11, im_solve_time_data[im_solve_time_indices,1], label="Isotropic Micromorphic",
             linewidth=af.LineWidth, marker="d", markersize=af.MarkerSize, color="rebeccapurple")
    plt.plot(E11, Fm_solve_time_data[Fm_solve_time_indices,1], label="Micromorphic Fung",
             linewidth=af.LineWidth, marker="s", markersize=af.MarkerSize, color="navy")

    if affine_exists:
        plt.plot(E11, Fa_solve_time_data[Fa_solve_time_indices,1], label="Affine Fung",
                 linewidth=af.LineWidth, marker="o", markersize=af.MarkerSize, color="mediumpurple")

    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"Green-Lagrange Strain $E_{11}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Solve Time (s)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "BiaxialSolveTime.png", dpi=300)
    plt.close(fig3)

# Plot of strain combinations used in the biaxal testing
fig4 = plt.figure(figsize=[6,5])
if fig4:
    plt.scatter(strain_pairs[:,0], strain_pairs[:,1], s=4*af.MarkerSize, 
                color="limegreen", label="Sun/Sacks Data")
    plt.plot(approx_E11, approx_E22, color="darkgreen", linewidth=af.LineWidth, 
             label=f"$E_{{{22}}}$ = {coefficients[0]:.2f} + {coefficients[1]:.2f}$E_{{{11}}}$")
    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"$E_{11}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel(r"$E_{22}$", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "SunSacksStrainCombos.png", dpi=300)
    plt.close(fig4)
