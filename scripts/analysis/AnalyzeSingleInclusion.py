import matplotlib.pyplot as plt 
import AuxiliaryFunctions as af
from meshes.SingleInclusionMesh import r_inc
from problems.SingleInclusion import LengthScales, prcnts, SubResultDirectories
from pathlib import Path

# Micro displacement gradient boundary condition types:
# 0 = zero-valued micro displacement gradient
# 1 = approxmate micro displacement gradient based on displacement boundary conditions
# 2 = use affine displacement gradient to approximate micro displacement gradient
bc_type = 1
ParentDirectory = str(af.ResultDir + "SingleInclusion/"  + str(SubResultDirectories[bc_type]))

# Mesh data
nodes = af.GetVTKArray(ParentDirectory + "4/micromorphic_Fung_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(nodes)[:,0]

bounds = [r_inc, 10.*r_inc] # Bounds to fit data to

micromorphic_isotropic_u_r, micromorphic_isotropic_C = [[] for p in prcnts], [[] for p in prcnts]
micromorphic_Fung_u_r, micromorphic_Fung_C = [[] for p in prcnts], [[] for p in prcnts]
affine_Fung_u_r, affine_Fung_C = [], []

for i in range(0,len(prcnts)):

    ResultDir = ParentDirectory + str(int(prcnts[i])) + "/"

    filename = ResultDir + "affine_Fung_result.vtk"
    affine_Fung_u_r.append(af.GetRadialDisplacements(filename))
    affine_Fung_C.append(af.GetBestFitExponent(filename, bounds))

    for j in range(0,len(LengthScales)):

        filename = ResultDir + "micromorphic_isotropic_result_" + str(j) + ".vtk"
        micromorphic_isotropic_u_r[i].append(af.GetRadialDisplacements(filename))
        micromorphic_isotropic_C[i].append(af.GetBestFitExponent(filename, bounds))

        filename = ResultDir + "micromorphic_Fung_result_" + str(j) + ".vtk"
        micromorphic_Fung_u_r[i].append(af.GetRadialDisplacements(filename))
        micromorphic_Fung_C[i].append(af.GetBestFitExponent(filename, bounds))

micromorphic_isotropic_free_energy  = af.GetCSVFile(ParentDirectory + "micromorphic_isotropic_free_energy.csv")
micromorphic_Fung_free_energy = af.GetCSVFile(ParentDirectory + "micromorphic_Fung_free_energy.csv")
affine_Fung_free_energy = af.GetCSVFile(ParentDirectory + "affine_Fung_free_energy.csv")

PlotPath = Path(af.PlotDir)
PlotPath.mkdir(parents=True, exist_ok=True)

# Plot of Fung displacement fields for different length scales
fig1 = plt.figure(figsize=[8,5])
if fig1:

    p = 0 # corresponds to 4% contraction

    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][0]/r_inc, label=r"$l = 0.01 r_{inc}$",
                s=af.MarkerSize, color="firebrick")
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][5]/r_inc, label=r"$l = 0.32 r_{inc}$",
                s=af.MarkerSize, color="darkorange")
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][6]/r_inc, label=r"$l = 0.64 r_{inc}$",
                s=af.MarkerSize, color="forestgreen")
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][8]/r_inc, label=r"$l = 2.56 r_{inc}$",
                s=af.MarkerSize, color="royalblue")
    plt.plot([1., 10.], [(prcnts[p]/100.), af.ElasticFunc(10.,(prcnts[p]/100.),1)], label="Elasticity", 
             color="black", linewidth=af.LineWidth-1, linestyle="dashed")

    offset_factor = 1.2
    
    # Nonlocal slope triangle
    x_start = 1.8
    y_start = (offset_factor-0.2)*af.ElasticFunc(x_start, (prcnts[p]/100.), 0.52)
    x_end = 2.*x_start
    y_end = (offset_factor-0.2)*af.ElasticFunc(x_end, (prcnts[p]/100.), 0.52)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.53, y_start*0.82, "-0.52", fontsize=20)

    # Elastic slope triangle
    x_start = 2.8
    y_start = (1./offset_factor)*af.ElasticFunc(x_start, (prcnts[p]/100.), 1.)
    x_end = 2.*x_start
    y_end = (1./offset_factor)*af.ElasticFunc(x_end, (prcnts[p]/100.), 1.)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.1, y_end*1.14, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 8.])
    plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "FungSingleInclusionDisplacements.png", dpi=300)
    plt.close(fig1)

# Plot of isotropic displacement fields for different length scales
fig2 = plt.figure(figsize=[8,4])
if not fig2:

    p = 0 # corresponds to 4% contraction

    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][0]/r_inc, label=r"$l = 0.01 r_{inc}$",
                s=af.MarkerSize, color="royalblue")
    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][5]/r_inc, label=r"$l = 0.32 r_{inc}$",
                s=af.MarkerSize, color="mediumpurple")
    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][6]/r_inc, label=r"$l = 0.64 r_{inc}$",
                s=af.MarkerSize, color="firebrick")
    plt.scatter(r/r_inc, micromorphic_isotropic_u_r[p][8]/r_inc, label=r"$l = 2.56 r_{inc}$",
                s=af.MarkerSize, color="darkorange")
    plt.plot([1., 10.], [(prcnts[p]/100.), af.ElasticFunc(10.,(prcnts[p]/100.),1)], color="black", 
             linewidth=2, linestyle="dashed", label="Elasticity")
    
    offset_factor = 1.1
    
    # Nonlocal slope triangle
    x_start = 1.8
    y_start = (offset_factor-0.15)*af.ElasticFunc(x_start, (prcnts[p]/100.), 0.52)
    x_end = 2.*x_start
    y_end = (offset_factor-0.15)*af.ElasticFunc(x_end, (prcnts[p]/100.), 0.52)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.53, y_start*0.82, "-0.52", fontsize=20)

    # Elastic slope triangle
    x_start = 2.8
    y_start = (1./offset_factor)*af.ElasticFunc(x_start, (prcnts[p]/100.), 1.)
    x_end = 2.*x_start
    y_end = (1./offset_factor)*af.ElasticFunc(x_end, (prcnts[p]/100.), 1.)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.04, y_end*1.08, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "IsotropicSingleInclusionDisplacements.png", dpi=300)
    plt.close(fig2)

# Affine Fung vs micromorphic Fung displacement fields at 4% strain
fig3 = plt.figure(figsize=[8,4])
if fig3:

    p = 0 # Corresponds to 4% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="midnightblue", s=af.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][-2]/r_inc, label="Micromorphic Fung", 
                color="cornflowerblue", s=af.MarkerSize)
    plt.plot([1., 10.], [(prcnts[p]/100.), af.ElasticFunc(10.,(prcnts[p]/100.),1)], color="black", 
                linewidth=2, linestyle="dashed", label="Linear Elasticity")

    offset_factor = 1.2

    # Elastic slope triangle
    x_start = 2.8
    y_start = (1./offset_factor)*af.ElasticFunc(x_start, (prcnts[p]/100.), 1.)
    x_end = 2.*x_start
    y_end = (1./offset_factor)*af.ElasticFunc(x_end, (prcnts[p]/100.), 1.)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.08, y_end*1.12, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig3)

# Affine Fung vs micromorphic Fung displacement fields at 8% strain
fig4 = plt.figure(figsize=[8,4])
if fig4:

    p = 1 # Corresponds to 8% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="darkgreen", s=af.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][-2]/r_inc, label="Micromorphic Fung", 
                color="limegreen", s=af.MarkerSize)
    plt.plot([1., 10.], [(prcnts[p]/100.), af.ElasticFunc(10.,(prcnts[p]/100.),1)], color="black", 
                linewidth=2, linestyle="dashed", label="Linear Elasticity")

    offset_factor = 1.2

    # Elastic slope triangle
    x_start = 2.8
    y_start = (1./offset_factor)*af.ElasticFunc(x_start, (prcnts[p]/100.), 1.)
    x_end = 2.*x_start
    y_end = (1./offset_factor)*af.ElasticFunc(x_end, (prcnts[p]/100.), 1.)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.08, y_end*1.12, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig4)

# Affine Fung vs micromorphic Fung displacement fields at 16% strain
fig5 = plt.figure(figsize=[8,4])
if fig5:

    p = 3 # Corresponds to 16% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="rebeccapurple", s=af.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][-2]/r_inc, label="Micromorphic Fung", 
                color="plum", s=af.MarkerSize)
    plt.plot([1., 10.], [(prcnts[p]/100.), af.ElasticFunc(10.,(prcnts[p]/100.),1)], color="black", 
                linewidth=2, linestyle="dashed", label="Linear Elasticity")

    offset_factor = 1.2

    # Elastic slope triangle
    x_start = 2.8
    y_start = (1./offset_factor)*af.ElasticFunc(x_start, (prcnts[p]/100.), 1.)
    x_end = 2.*x_start
    y_end = (1./offset_factor)*af.ElasticFunc(x_end, (prcnts[p]/100.), 1.)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.08, y_end*1.12, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig5)

# Affine Fung vs micromorphic Fung displacement fields at 32% strain
fig6 = plt.figure(figsize=[8,4])
if fig6:

    p = 7 # Corresponds to 32% strain

    plt.scatter(r/r_inc, affine_Fung_u_r[p]/r_inc, label="Affine Fung", 
                color="darkred", s=af.MarkerSize)
    plt.scatter(r/r_inc, micromorphic_Fung_u_r[p][-2]/r_inc, label="Micromorphic Fung", 
                color="salmon", s=af.MarkerSize)
    plt.plot([1., 10.], [(prcnts[p]/100.), af.ElasticFunc(10.,(prcnts[p]/100.),1)], color="black", 
                linewidth=2, linestyle="dashed", label="Linear Elasticity")

    offset_factor = 1.2

    # Elastic slope triangle
    x_start = 2.8
    y_start = (1./offset_factor)*af.ElasticFunc(x_start, (prcnts[p]/100.), 1.)
    x_end = 2.*x_start
    y_end = (1./offset_factor)*af.ElasticFunc(x_end, (prcnts[p]/100.), 1.)
    plt.plot([x_start, x_end], [y_end, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.08, y_end*1.12, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(prcnts[p]/100.)/8., 1.25*(prcnts[p]/100.)])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "AffineMicromorphicFungComparison" + str(int(prcnts[p])) + ".png", dpi=300)
    plt.close(fig6)

# Comparison of Fung micromorphic and isotropic micromorphic exponents
fig7 = plt.figure(figsize=[8,5])
if fig7:
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[0], marker="^", label="4% Contraction",
                color="royalblue", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[1], marker="s", label="8% Contraction",
                color="mediumpurple", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[2], marker="d", label="12% Contraction",
                color="firebrick", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([l/r_inc for l in LengthScales], micromorphic_Fung_C[3], marker="o", label="16% Contraction",
                color="darkorange", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.legend(fontsize=af.FontSize-2)
    plt.xlabel(r"Normalized Length Scale $(l/r_{inc})$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.xscale("log")
    plt.ylabel(r"Best-Fit Exponent $(n)$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.ylim([0.4, 1.])
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "FungVsIsotropicExponentComparison.png", dpi=300)
    plt.close(fig7)

# Comparison of Helmholtz energy as a function of radial contraction
fig8 = plt.figure(figsize=[7,4])
if fig8:
    plt.plot(prcnts, micromorphic_Fung_free_energy[:,1], label="Micromorphic Fung",
                linewidth=af.LineWidth+1, color="rebeccapurple", marker="s", markersize=af.MarkerSize+1)
    plt.plot(prcnts, micromorphic_isotropic_free_energy[:,1], label="Micromorphic Isotropic",
                linewidth=af.LineWidth, color="royalblue", marker="d", markersize=af.MarkerSize-1)
    plt.plot(prcnts, affine_Fung_free_energy[:,1], label="Affine Fung",
                linewidth=af.LineWidth, color="darkorange", marker="^", markersize=af.MarkerSize)
    plt.legend(fontsize=af.FontSize-2, loc="lower right")
    plt.xticks(fontsize=af.FontSize)
    plt.xlabel("Inclusion Radial Contraction Percentage (%)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylabel("Helmholtz Free Energy (J)", fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "SingleInclusionHelmholtzEnergy.png", dpi=300)
    plt.close(fig8)
