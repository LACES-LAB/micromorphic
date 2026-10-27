import paths
import analysis.aux as aa
from meshes.CrackMesh import h2
from problems.Crack import ResultDir
import matplotlib.pyplot as plt

affine_Fung_stress, micromorphic_Fung_stress = [], []
affine_isotropic_stress, micromorphic_isotropic_stress = [], []

affine_Fung_exists = aa.CheckExistence(ResultDir + "affine_Fung_result_0.vtk")
micromorphic_Fung_exists = aa.CheckExistence(ResultDir + "micromorphic_Fung_result_0.vtk")

for i in range(0, len(h2)):

    if affine_Fung_exists:
        filename = ResultDir + "affine_Fung_result_" + str(i) + ".vtk"
        affine_Fung_stress.append(max(aa.GetVTKArray(filename, "sigma3")))

    if micromorphic_Fung_exists:
        filename = ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk"
        micromorphic_Fung_stress.append(max(aa.GetVTKArray(filename, "sigma3")))

    filename = ResultDir + "affine_isotropic_result_" + str(i) + ".vtk"
    affine_isotropic_stress.append(max(aa.GetVTKArray(filename, "sigma3")))

    filename = ResultDir + "micromorphic_isotropic_result_" + str(i) + ".vtk"
    micromorphic_isotropic_stress.append(max(aa.GetVTKArray(filename, "sigma3")))

aa.CreateDirectory(aa.PlotDir)

fig1 = plt.figure(figsize=[6,4])
if fig1 and affine_Fung_exists and micromorphic_Fung_exists:
    plt.plot(h2, affine_Fung_stress, color="firebrick", marker="s", 
                markersize=aa.MarkerSize+2, linewidth=aa.LineWidth+2, label="Affine Fung")
    plt.plot(h2, micromorphic_Fung_stress, color="tomato", marker="^", 
                markersize=aa.MarkerSize, linewidth=aa.LineWidth, label="Micromorphic Fung")
    plt.legend(fontsize=aa.FontSize)
    plt.xscale("log")
    plt.xlabel("Mesh Size at Crack Tip (m)", fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylabel(r"$\sigma_{yy}$", fontsize=aa.FontSize)
    plt.tick_params(axis='both', labelsize=aa.FontSize) 
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "CrackTipFungStress.png", dpi=300)
    plt.close(fig1)

fig2 = plt.figure(figsize=[6,4])
if fig2:
    plt.plot(h2, affine_isotropic_stress, color="darkorchid", linewidth=aa.LineWidth+2, 
                markersize=aa.MarkerSize+2, marker="o", label="Affine Isotropic")
    plt.plot(h2, micromorphic_isotropic_stress, color="plum", linewidth=aa.LineWidth, 
                markersize=aa.MarkerSize, marker="d", label="Micromorphic Isotropic")
    plt.legend(fontsize=aa.FontSize)
    plt.xscale("log")
    plt.xlabel("Mesh Size at Crack Tip (m)", fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylabel(r"$\sigma_{yy}$", fontsize=aa.FontSize)
    plt.tick_params(axis='both', labelsize=aa.FontSize) 
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "CrackTipIsotropicStress.png", dpi=300)
    plt.close(fig2)
