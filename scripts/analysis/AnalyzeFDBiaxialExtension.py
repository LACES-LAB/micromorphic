import AuxiliaryFunctions as af
from problems.MicromorphicFungFDBiaxialExtension import ResultDir, T
import matplotlib.pyplot as plt
from numpy import argsort, zeros, logspace, log10, linspace
from numpy.polynomial import Polynomial

# Fm = Fung micromorphic, Fa = Fung affine

# What data do we have?
affine_exists = af.CheckExistence("../../affine/results/BiaxialExtension/Fung_Biaxial_Result_0.vtk")
Sun_Sacks_data_exists = af.CheckExistence(ResultDir + "S11.csv") and af.CheckExistence(ResultDir + "S22.csv")

# PK2 S11 and S22
Fm_stresses = [[], []]
Fa_stresses = [[], []] 

# Green-Lagrange strain E11 and E22
Fm_strains = [[], []]
Fa_strains = [[], []] 

# Stress/strain data
for i in range(0, len(T)):
    filename = str(ResultDir + "Fung_FD_micromorphic_result_" + str(i) + ".vtk")
    Fm_stresses[0].append(af.GetAverageFieldValue(filename, "S0"))
    Fm_stresses[1].append(af.GetAverageFieldValue(filename, "S3"))
    Fm_strains[0].append(af.GetAverageFieldValue(filename, "E0"))
    Fm_strains[1].append(af.GetAverageFieldValue(filename, "E3"))

    if affine_exists:
        filename = str("../../affine/results/BiaxialExtension/Fung_Biaxial_Result_" + str(i) + ".vtk")
        Fa_stresses[0].append(af.GetAverageFieldValue(filename, "S0"))
        Fa_stresses[1].append(af.GetAverageFieldValue(filename, "S3"))
        Fa_strains[0].append(af.GetAverageFieldValue(filename, "E0"))
        Fa_strains[1].append(af.GetAverageFieldValue(filename, "E3"))

# For phi boundary condition computation
#print([float(f"{float(strain):.4f}") for strain in Fa_strains[0]])
#print([float(f"{float(strain):.4f}") for strain in Fa_strains[1]])

# Free energy data
im_free_energy_data = af.GetCSVFile(ResultDir + "isotropic_free_energy.csv")
im_free_energy_data = im_free_energy_data[argsort(im_free_energy_data[:,0]), 1]

Fm_free_energy_data = af.GetCSVFile(ResultDir + "Fung_free_energy.csv")
Fm_free_energy_data = Fm_free_energy_data[argsort(Fm_free_energy_data[:,0]), 1]

if affine_exists:
    Fa_free_energy_data = af.GetCSVFile("../../affine/results/BiaxialExtension/Fung_free_energy.csv")
    Fa_free_energy_data = Fa_free_energy_data[argsort(Fa_free_energy_data[:,0]), 1]

# Total solve time data
im_solve_time_data = af.GetCSVFile(ResultDir + "isotropic_solve_time.csv")
im_solve_time = im_solve_time_data[argsort(im_solve_time_data[:,0]), 1][-1]

Fm_solve_time_data = af.GetCSVFile(ResultDir + "Fung_solve_time.csv")
Fm_solve_time = Fm_solve_time_data[argsort(Fm_solve_time_data[:,0]), 1][-1]

if affine_exists:    
    Fa_solve_time_data = af.GetCSVFile("../../affine/results/BiaxialExtension/Fung_solve_time.csv")
    Fa_solve_time = Fa_solve_time_data[argsort(Fa_solve_time_data[:,0]), 1][-1]

print("im/fa ratio:", im_solve_time/Fa_solve_time)
print("fm/fa ratio:", Fm_solve_time/Fa_solve_time)

# Sun/Sacks data best fit E11 and E22 strain combos
if Sun_Sacks_data_exists:
    
    SunSacksData1 = af.GetCSVFile(ResultDir + "S11.csv")
    SunSacksData2 = af.GetCSVFile(ResultDir + "S22.csv")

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
    # Factor of 1e3 is to convert all data to kPa
    plt.plot(Fm_strains[0], [s/1e3 for s in Fm_stresses[0]], color="navy", marker="o", linewidth=af.LineWidth,
             label=r"Micromorphic Fung $E_{11}/S_{11}$", markersize=af.MarkerSize-1)
    plt.plot(Fm_strains[1], [s/1e3 for s in Fm_stresses[1]], color="rebeccapurple", marker="s", linewidth=af.LineWidth,
             label=r"Micromorphic Fung $E_{22}/S_{22}$", markersize=af.MarkerSize-1)
    
    if affine_exists:
        plt.plot(Fa_strains[0], [s/1e3 for s in Fa_stresses[0]], color="royalblue", marker="^", linewidth=af.LineWidth,
                 label=r"Affine Fung $E_{11}/S_{11}$", markersize=af.MarkerSize-3)
        plt.plot(Fa_strains[1], [s/1e3 for s in Fa_stresses[1]], color="mediumpurple", marker="p", linewidth=af.LineWidth,
                 label=r"Affine Fung $E_{22}/S_{22}$", markersize=af.MarkerSize-3)

    if Sun_Sacks_data_exists:
        plt.scatter(SunSacksData1[:,0], SunSacksData1[:,1], s=4*af.MarkerSize, 
            label=r"Sun/Sacks $E_{11}/S_{11}$ Data", color="firebrick")
        plt.scatter(SunSacksData2[:,0], SunSacksData2[:,1], s=4*af.MarkerSize, 
                    label=r"Sun/Sacks $E_{22}/S_{22}$ Data", color="darkorange")
    
    plt.legend(fontsize=af.FontSize-1)
    plt.xlabel("Green-Lagrange Strain", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("PK2 Stress (kPa)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "BiaxialStressStrainComparison.png", dpi=300)
    plt.close(fig1)

# Helmholtz energy for each of the biaxial extension problem variations
fig2 = plt.figure(figsize=[7,4])
if fig2:
    plt.plot([t/1e3 for t in T], im_free_energy_data, label="Isotropic Micromorphic", linewidth=af.LineWidth, 
             marker="d", markersize=af.MarkerSize, color="firebrick")
    plt.plot([t/1e3 for t in T], Fm_free_energy_data, label="Micromorphic Fung", linewidth=af.LineWidth+1, 
             marker="s", markersize=af.MarkerSize+1, color="navy")

    if affine_exists:
        plt.plot([t/1e3 for t in T], Fa_free_energy_data, label="Affine Fung", linewidth=af.LineWidth-1, 
                 marker="o", markersize=af.MarkerSize-2, color="rebeccapurple")

    plt.legend(fontsize=af.FontSize-1)
    plt.xlabel("Biaxial Traction Applied (kPa)", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.xscale("log")
    plt.ylabel("Helmholtz Free Energy (kJ)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "BiaxialHelmholtzEnergy.png", dpi=300)
    plt.close(fig2)

# Solve time for each of the biaxial extension problems
fig3 = plt.figure(figsize=[7,4])
if fig3 and affine_exists:
    plt.bar(["Isotropic Micromorphic", "Affine Fung", "Micromorphic Fung"],
            [im_solve_time, Fa_solve_time, Fm_solve_time],
            color=["firebrick", "rebeccapurple", "navy"])
    plt.xticks(fontsize=af.FontSize-2)
    plt.ylabel("Solve Time (s)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "BiaxialSolveTime.png", dpi=300)
    plt.close(fig3)

# Plot of strain combinations used in the biaxal testing
fig4 = plt.figure(figsize=[6,5])
if fig4 and Sun_Sacks_data_exists:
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
