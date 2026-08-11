import AuxiliaryFunctions as af
import matplotlib.pyplot as plt
from meshes.CrackMesh import h2
from problems.Crack import ResultDir, factors

affine_Fung_stress, micromorphic_Fung_stress = [], []
affine_isotropic_stress, micromorphic_isotropic_stress = [], [[] for _ in range(0,len(factors))]

affine_Fung_exists = af.CheckExistence("affine_Fung_result_0.vtk")
micromorphic_Fung_exists = af.CheckExistence("micromorphic_Fung_result_0.vtk")

for i in range(0, len(h2)):

    if affine_Fung_exists:
        filename = ResultDir + "affine_Fung_result_" + str(i) + ".vtk"
        affine_Fung_stress.append(max(af.GetVTKArray(filename, "sigma3")))

    if micromorphic_Fung_exists:
        filename = ResultDir + "micromorphic_Fung_result_" + str(i) + ".vtk"
        micromorphic_Fung_stress.append(max(af.GetVTKArray(filename, "sigma3")))

    filename = ResultDir + "affine_isotropic_result_" + str(i) + ".vtk"
    affine_isotropic_stress.append(max(af.GetVTKArray(filename, "sigma3")))

    for j in range(0, len(factors)):

        filename = ResultDir + "micromorphic_isotropic_result_" + str(j*len(h2)+i) + ".vtk"
        micromorphic_isotropic_stress[j].append(max(af.GetVTKArray(filename, "sigma3")))



fig1 = plt.figure(figsize=[8,4])
if fig1 and affine_Fung_exists and micromorphic_Fung_exists:
    plt.plot(h2, affine_Fung_stress, color="firebrick", marker="^", 
                markersize=af.MarkerSize, linewidth=af.LineWidth, label="Affine Fung")
    plt.plot(h2, micromorphic_Fung_stress, color="mediumpurple", marker="s", 
                markersize=af.MarkerSize, linewidth=af.LineWidth,label="Micromorphic Fung")
    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel("Mesh Size at Crack Tip (m)", fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylabel(r"$\sigma_{yy}$", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "CrackTipFungStress.png", dpi=300)
    plt.close(fig1)

fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.plot(h2[:], affine_isotropic_stress[:], color="saddlebrown", 
             linewidth=af.LineWidth, markersize=af.MarkerSize, marker="s", label="Affine")
    plt.plot(h2[:], micromorphic_isotropic_stress[0][:], color="firebrick", 
             linewidth=af.LineWidth, marker="P", markersize=af.MarkerSize, label=r"Micromorphic, $f=1$")
    plt.plot(h2[:], micromorphic_isotropic_stress[1][:], color="darkorange", 
             linewidth=af.LineWidth, marker="o", markersize=af.MarkerSize, label=r"Micromorphic, $f=1e2$")
    plt.plot(h2[:], micromorphic_isotropic_stress[2][:], color="forestgreen", 
             linewidth=af.LineWidth, marker="^", markersize=af.MarkerSize, label=r"Micromorphic, $f=1e4$")

    #expected_scaling = [(3e2/sqrt(h)) for h in h2]
    #plt.plot(h2[4:], expected_scaling[4:], color="royalblue", linestyle="dashed", 
    #         linewidth=af.LineWidth, label=r"$K/\sqrt{h}$")
    
    plt.legend(fontsize=af.FontSize-1)
    plt.xscale("log")
    plt.xlabel("Mesh Size at Crack Tip (m)", fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylabel(r"$\sigma_{yy}$", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "CrackTipCouplingComparison.png", dpi=300)
    plt.close(fig2)
