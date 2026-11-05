import paths
import analysis.aux as aa
from meshes.SingleInclusionMesh import r_inc
from problems.SingleInclusion import LengthScales, prcnts, ParentDirectory
import matplotlib.pyplot as plt

# Mesh data
nodes = aa.GetVTKArray(ParentDirectory + "4/micromorphic_Fung_result_0.vtk", "nodes")
r = aa.ConvertNodesToPolarCoordinates(nodes)[:,0]

bounds = [r_inc, 20.*r_inc] # Bounds to fit data to (from Grimmer/Notbohm)

micromorphic_isotropic_u_r, micromorphic_isotropic_C = [[] for p in prcnts], [[] for p in prcnts]
micromorphic_Fung_u_r, micromorphic_Fung_C = [[] for p in prcnts], [[] for p in prcnts]
affine_isotropic_u_r, affine_isotropic_C = [], []
affine_Fung_u_r, affine_Fung_C = [], []

for i in range(0,len(prcnts)):

    ResultDir = ParentDirectory + str(int(prcnts[i])) + "/"

    filename = ResultDir + "affine_Fung_result.vtk"
    affine_Fung_u_r.append(aa.GetRadialDisplacements(filename))
    affine_Fung_C.append(aa.GetBestFitExponent(filename, bounds))

    filename = ResultDir + "affine_isotropic_result.vtk"
    affine_isotropic_u_r.append(aa.GetRadialDisplacements(filename))
    affine_isotropic_C.append(aa.GetBestFitExponent(filename, bounds))

    for j in range(0,len(LengthScales)):

        filename = ResultDir + "micromorphic_isotropic_result_" + str(j) + ".vtk"
        micromorphic_isotropic_u_r[i].append(aa.GetRadialDisplacements(filename))
        micromorphic_isotropic_C[i].append(aa.GetBestFitExponent(filename, bounds))

        filename = ResultDir + "micromorphic_Fung_result_" + str(j) + ".vtk"
        micromorphic_Fung_u_r[i].append(aa.GetRadialDisplacements(filename))
        micromorphic_Fung_C[i].append(aa.GetBestFitExponent(filename, bounds))

micromorphic_Fung_free_energy = aa.GetCSVFile(ParentDirectory + "micromorphic_Fung_free_energy.csv")
affine_Fung_free_energy = aa.GetCSVFile(ParentDirectory + "affine_Fung_free_energy.csv")

aa.CreateDirectory(aa.PlotDir)

# Plot of Fung displacement fields for different length scales
fig1 = plt.figure(figsize=[8,5])
if fig1:

    p = 0 # corresponds to 4% contraction

    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][0]/r_inc, label=r"$l = r_{inc}/16$",
                s=aa.MarkerSize, color="firebrick")
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][2]/r_inc, label=r"$l = r_{inc}/4$",
                s=aa.MarkerSize, color="darkorange")
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][4]/r_inc, label=r"$l = r_{inc}$",
                s=aa.MarkerSize, color="forestgreen")
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][5]/r_inc, label=r"$l = 2 r_{inc}$",
                s=aa.MarkerSize, color="royalblue")
    plt.scatter(r/r_inc, affine_isotropic_u_r[p]/r_inc, label="Isotropic Elasticity",
                s=aa.MarkerSize, color="black")

    # Nonlocal slope triangle
    exponent = 0.4
    offset_factor = 1.1
    x_start = 1.8
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 2.*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.58, y_start*0.86, f"-{exponent:.2f}", fontsize=20)

    # Elastic slope triangle
    exponent = 1.
    offset_factor = 0.7
    x_start = 2.4
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 1.6*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.05, y_end*1.07, f"-{exponent:.2f}", fontsize=20)

    plt.legend(fontsize=aa.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 8.])
    plt.xlabel(r"$r/r_{inc}$", fontsize=aa.FontSize+2)
    plt.xticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r}/r_{inc}$", fontsize=aa.FontSize+2)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "FungSingleInclusionDisplacements.png", dpi=300)
    plt.close(fig1)

# Plot of isotropic displacement fields for different length scales
fig2 = plt.figure(figsize=[8,4])
if not fig2:

    p = 0 # corresponds to 4% contraction

    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][0]/r_inc, label=r"$l = r_{inc}/16$",
                s=aa.MarkerSize, color="royalblue")
    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][2]/r_inc, label=r"$l = r_{inc}/4$",
                s=aa.MarkerSize, color="mediumpurple")
    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][4]/r_inc, label=r"$l = r_{inc}$",
                s=aa.MarkerSize, color="firebrick")
    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][5]/r_inc, label=r"$l = 2 r_{inc}$",
                s=aa.MarkerSize, color="darkorange")
    plt.scatter(r/r_inc, affine_isotropic_u_r[p]/r_inc, label="Isotropic Elasticity",
                s=aa.MarkerSize, color="black")
    
    # Nonlocal slope triangle
    exponent = 0.52
    offset_factor = 1.1
    x_start = 1.8
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 2.*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.53, y_start*0.82, f"-{exponent:.2f}", fontsize=20)

    # Elastic slope triangle
    exponent = 1.
    offset_factor = 0.9
    x_start = 2.8
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 2.*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.04, y_end*1.08, f"-{exponent:.2f}", fontsize=20)

    plt.legend(fontsize=aa.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=aa.FontSize+2)
    plt.xticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=aa.FontSize+2)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "IsotropicSingleInclusionDisplacements.png", dpi=300)
    plt.close(fig2)

# Affine Fung vs micromorphic Fung displacement fields at 4% strain
fig3 = plt.figure(figsize=[7,4])
if fig3:

    p = 0 # Corresponds to 4% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="mediumblue", s=aa.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][4]/r_inc, label="Micromorphic Fung", 
                color="cornflowerblue", s=aa.MarkerSize)
    plt.scatter(r/r_inc, affine_isotropic_u_r[p]/r_inc, label="Isotropic Elasticity",
                s=aa.MarkerSize, color="black")

    # Elastic slope triangle
    exponent = 1.
    offset_factor = 0.66
    x_start = 2.8
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 1.8*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.05, y_end*1.07, f"-{exponent:.2f}", fontsize=20)

    plt.legend(fontsize=aa.FontSize-2, loc="upper right")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=aa.FontSize+2)
    plt.xticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=aa.FontSize+2)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig3)

# Affine Fung vs micromorphic Fung displacement fields at 8% strain
fig4 = plt.figure(figsize=[7,4])
if fig4:

    p = 1 # Corresponds to 8% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="darkgreen", s=aa.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][4]/r_inc, label="Micromorphic Fung", 
                color="limegreen", s=aa.MarkerSize)
    plt.scatter(r/r_inc, affine_isotropic_u_r[p]/r_inc, label="Isotropic Elasticity",
                s=aa.MarkerSize, color="black")

    # Elastic slope triangle
    exponent = 1.
    offset_factor = 0.71
    x_start = 3.
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 1.8*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.05, y_end*1.07, f"-{exponent:.2f}", fontsize=20)

    plt.legend(fontsize=aa.FontSize-2, loc="upper right")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=aa.FontSize+2)
    plt.xticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=aa.FontSize+2)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig4)

# Affine Fung vs micromorphic Fung displacement fields at 16% strain
fig5 = plt.figure(figsize=[7,4])
if fig5:

    p = 3 # Corresponds to 16% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="rebeccapurple", s=aa.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][4]/r_inc, label="Micromorphic Fung", 
                color="plum", s=aa.MarkerSize)
    plt.scatter(r/r_inc, affine_isotropic_u_r[p]/r_inc, label="Isotropic Elasticity",
                s=aa.MarkerSize, color="black")

    # Elastic slope triangle
    exponent = 1.
    offset_factor = 0.86
    x_start = 3.5
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 1.8*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.05, y_end*1.07, f"-{exponent:.2f}", fontsize=20)

    plt.legend(fontsize=aa.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=aa.FontSize+2)
    plt.xticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=aa.FontSize+2)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig5)

# Affine Fung vs micromorphic Fung displacement fields at 32% strain
fig6 = plt.figure(figsize=[7,4])
if fig6:

    p = 7 # Corresponds to 32% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="darkred", s=aa.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][4]/r_inc, label="Micromorphic Fung", 
                color="salmon", s=aa.MarkerSize)
    plt.scatter(r/r_inc, affine_isotropic_u_r[p]/r_inc, label="Isotropic Elasticity",
                s=aa.MarkerSize, color="black")

    # Elastic slope triangle
    exponent = 1.
    offset_factor = 1.02
    x_start = 4.
    y_start = offset_factor*aa.ElasticFunc(x_start, (prcnts[p]/100.), exponent)
    x_end = 1.8*x_start
    y_end = offset_factor*aa.ElasticFunc(x_end, (prcnts[p]/100.), exponent)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=aa.LineWidth)
    plt.text(x_start*1.05, y_end*1.07, f"-{exponent:.2f}", fontsize=20)

    plt.legend(fontsize=aa.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=aa.FontSize+2)
    plt.xticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=aa.FontSize+2)
    plt.yticks(fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig6)

# Comparison of Fung micromorphic exponents
fig7 = plt.figure(figsize=[8,5])
if fig7:
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[0], marker="s", label="4% Contraction",
                color="forestgreen", markersize=aa.MarkerSize, linewidth=aa.LineWidth)
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[1], marker="d", label="8% Contraction",
                color="royalblue", markersize=aa.MarkerSize, linewidth=aa.LineWidth)
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[3], marker="^", label="16% Contraction",
                color="mediumpurple", markersize=aa.MarkerSize, linewidth=aa.LineWidth)
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[5], marker="p", label="24% Contraction",
                    color="firebrick", markersize=aa.MarkerSize, linewidth=aa.LineWidth)
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[7], marker="o", label="32% Contraction",
                color="darkorange", markersize=aa.MarkerSize, linewidth=aa.LineWidth)
    plt.legend(fontsize=aa.FontSize-2)
    plt.xlabel(r"Normalized Length Scale $(l/r_{inc})$", fontsize=aa.FontSize+2)
    plt.xticks(fontsize=aa.FontSize)
    plt.xscale("log")
    plt.ylabel(r"Best-Fit Exponent $(n)$", fontsize=aa.FontSize+2)
    plt.yticks(fontsize=aa.FontSize)
    plt.ylim([0.4, 1.])
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "ExponentComparison.png", dpi=300)
    plt.close(fig7)

# Comparison of Helmholtz energy as a function of radial contraction
fig8 = plt.figure(figsize=[6,4])
if fig8:
    plt.plot(prcnts, micromorphic_Fung_free_energy[:,1], label="Micromorphic Fung",
                linewidth=aa.LineWidth, color="rebeccapurple", marker="p", markersize=aa.MarkerSize+1)
    plt.plot(prcnts, affine_Fung_free_energy[:,1], label="Affine Fung",
                linewidth=aa.LineWidth, color="mediumpurple", marker="d", markersize=aa.MarkerSize)
    plt.legend(fontsize=aa.FontSize-2, loc="lower right")
    plt.xticks(fontsize=aa.FontSize)
    plt.xlabel("Inclusion Radial Contraction Percentage (%)", fontsize=aa.FontSize)
    plt.yticks(fontsize=aa.FontSize)
    plt.yscale("log")
    plt.ylabel("Helmholtz Free Energy (J)", fontsize=aa.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "SingleInclusionHelmholtzEnergy.png", dpi=300)
    plt.close(fig8)
