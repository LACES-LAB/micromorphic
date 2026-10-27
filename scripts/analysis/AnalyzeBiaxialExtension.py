import paths
import analysis.aux as aa
from problems.BiaxialExtension import ResultDir, T
import matplotlib.pyplot as plt
from numpy import argsort, zeros, logspace, log10, linspace
from numpy.polynomial import Polynomial

# Fm = Fung micromorphic
# Fa = Fung affine

# What data do we have?
affine_exists = aa.CheckExistence(ResultDir + "affine_Fung_result_0.vtk")
Sun_Sacks_data_exists = aa.CheckExistence(ResultDir + "S11.csv") and aa.CheckExistence(ResultDir + "S22.csv")

aa.CreateDirectory(aa.PlotDir)

# PK2 S11 and S22
Fm_stresses = [[], []]
Fa_stresses = [[], []] 

# Green-Lagrange strain E11 and E22
Fm_strains = [[], []]
Fa_strains = [[], []] 

# Stress/strain data
for i in range(0, len(T)):
    filename = str(ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk")
    Fm_stresses[0].append(aa.GetAverageFieldValue(filename, "S0"))
    Fm_stresses[1].append(aa.GetAverageFieldValue(filename, "S3"))
    Fm_strains[0].append(aa.GetAverageFieldValue(filename, "E0"))
    Fm_strains[1].append(aa.GetAverageFieldValue(filename, "E3"))

    if affine_exists:
        filename = str(ResultDir + "affine_Fung_result_" + str(i) + ".vtk")
        Fa_stresses[0].append(aa.GetAverageFieldValue(filename, "S0"))
        Fa_stresses[1].append(aa.GetAverageFieldValue(filename, "S3"))
        Fa_strains[0].append(aa.GetAverageFieldValue(filename, "E0"))
        Fa_strains[1].append(aa.GetAverageFieldValue(filename, "E3"))

# Free energy data
im_free_energy_data = aa.GetCSVFile(ResultDir + "micromorphic_isotropic_free_energy.csv")
im_free_energy_data = im_free_energy_data[argsort(im_free_energy_data[:,0]), 1]

Fm_free_energy_data = aa.GetCSVFile(ResultDir + "micromorphic_Fung_free_energy.csv")
Fm_free_energy_data = Fm_free_energy_data[argsort(Fm_free_energy_data[:,0]), 1]

if affine_exists:
    Fa_free_energy_data = aa.GetCSVFile(ResultDir + "affine_Fung_free_energy.csv")
    Fa_free_energy_data = Fa_free_energy_data[argsort(Fa_free_energy_data[:,0]), 1]

# Sun/Sacks data best fit E11 and E22 strain combos
if Sun_Sacks_data_exists:
    
    SunSacksData1 = aa.GetCSVFile(ResultDir + "S11.csv")
    SunSacksData2 = aa.GetCSVFile(ResultDir + "S22.csv")

    target_stresses = logspace(log10(8.), log10(900.), num=30)
    strain_pairs = zeros((target_stresses.size, 2))

    for i in range(0, target_stresses.size):
        
        min_stress_diff = 10.
        for j in range(0, SunSacksData1.shape[0]):
            stress_diff = abs(SunSacksData1[j,1] - target_stresses[i])
            if stress_diff < min_stress_diff:
                min_stress_diff = stress_diff 
                idx1 = j
        
        min_stress_diff = 10.
        for k in range(0, SunSacksData2.shape[0]):
            stress_diff = abs(SunSacksData2[k,1] - target_stresses[i])
            if stress_diff < min_stress_diff:
                min_stress_diff = stress_diff 
                idx2 = k

        strain_pairs[i,0] = SunSacksData1[idx1,0]
        strain_pairs[i,1] = SunSacksData2[idx2,0]

    lin_approx = Polynomial.fit(strain_pairs[:,0], strain_pairs[:,1], deg=1)
    coefficients = lin_approx.convert().coef
    approx_E11 = linspace(0.04, 0.14, 10)
    approx_E22 = lin_approx(approx_E11)

# Stress-strain curves for the isotropic micromorphic, Fung micromorphic, and affine Fung models
fig1 = plt.figure(figsize=[8,5])
if fig1:

    if Sun_Sacks_data_exists:
        plt.scatter(SunSacksData1[:,0], SunSacksData1[:,1], s=4*aa.MarkerSize, 
                    label=r"Sun/Sacks $E_{11}/S_{11}$ Data", color="firebrick")
        plt.scatter(SunSacksData2[:,0], SunSacksData2[:,1], s=4*aa.MarkerSize, 
                    label=r"Sun/Sacks $E_{22}/S_{22}$ Data", color="darkorange")
    
    if affine_exists:
        plt.plot(Fa_strains[0], [s/1e3 for s in Fa_stresses[0]], color="navy", marker="s", linewidth=aa.LineWidth,
                    label=r"Affine Fung $E_{11}/S_{11}$", markersize=aa.MarkerSize)
        plt.plot(Fa_strains[1], [s/1e3 for s in Fa_stresses[1]], color="rebeccapurple", marker="o", linewidth=aa.LineWidth,
                    label=r"Affine Fung $E_{22}/S_{22}$", markersize=aa.MarkerSize)
    
    # Factor of 1e3 is to convert all data to kPa
    plt.plot(Fm_strains[0], [s/1e3 for s in Fm_stresses[0]], color="royalblue", marker="X", linewidth=aa.LineWidth-1,
                label=r"Micromorphic Fung $E_{11}/S_{11}$", markersize=aa.MarkerSize-2)
    plt.plot(Fm_strains[1], [s/1e3 for s in Fm_stresses[1]], color="mediumpurple", marker="*", linewidth=aa.LineWidth-1,
                label=r"Micromorphic Fung $E_{22}/S_{22}$", markersize=aa.MarkerSize-2)

    plt.legend(fontsize=aa.FontSize-1)
    plt.xlabel("Green-Lagrange Strain", fontsize=aa.FontSize)
    plt.xticks(fontsize=aa.FontSize)
    plt.ylabel("PK2 Stress (kPa)", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "BiaxialStressStrainComparison.png", dpi=300)
    plt.close(fig1)

# Helmholtz energy for each of the biaxial extension problem variations
fig2 = plt.figure(figsize=[7,4])
if fig2:
    plt.plot([t/1e3 for t in T], Fm_free_energy_data, label="Micromorphic Fung", linewidth=aa.LineWidth+1, 
                marker="s", markersize=aa.MarkerSize+1, color="navy")
    #plt.plot([t/1e3 for t in T], im_free_energy_data, label="Micromorphic Isotropic", linewidth=aa.LineWidth, 
    #            marker="d", markersize=aa.MarkerSize, color="royalblue")
    if affine_exists:
        plt.plot([t/1e3 for t in T], Fa_free_energy_data, label="Affine Fung", linewidth=aa.LineWidth-1, 
                 marker="^", markersize=aa.MarkerSize-1, color="royalblue")

    plt.legend(fontsize=aa.FontSize-2)
    plt.xlabel("Biaxial Traction Applied (kPa)", fontsize=aa.FontSize)
    plt.xticks(fontsize=aa.FontSize)
    #plt.xscale("log")
    plt.ylabel("Helmholtz Free Energy (kJ)", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "BiaxialHelmholtzEnergy.png", dpi=300)
    plt.close(fig2)

# Plot of strain combinations used in the biaxal testing
fig3 = plt.figure(figsize=[6,5])
if not fig3 and Sun_Sacks_data_exists:
    plt.scatter(strain_pairs[:,0], strain_pairs[:,1], s=4*aa.MarkerSize, 
                color="limegreen", label="Sun/Sacks Data")
    plt.plot(approx_E11, approx_E22, color="darkgreen", linewidth=aa.LineWidth, 
             label=f"$E_{{{22}}}$ = {coefficients[0]:.2f} + {coefficients[1]:.2f}$E_{{{11}}}$")
    plt.legend(fontsize=aa.FontSize)
    plt.xlabel(r"$E_{11}$", fontsize=aa.FontSize)
    plt.xticks(fontsize=aa.FontSize)
    plt.ylabel(r"$E_{22}$", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "SunSacksStrainCombos.png", dpi=300)
    plt.close(fig3)
