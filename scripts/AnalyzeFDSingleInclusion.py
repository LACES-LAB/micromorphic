import matplotlib.pyplot as plt 
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius
from MicromorphicFungFDSingleInclusion import ResultDirectory, LengthScales
from pathlib import Path

# Mesh data
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(nodes)[:,0]

isotropic_u_r, isotropic_C = [], [] # Isotropic data
Fung_u_r, Fung_C = [], [] # Fung data

for i in range(0,len(LengthScales)):

    FitBounds = [InclusionRadius, 1.2*InclusionRadius + 3.*LengthScales[i]]
    
    filename = ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk"
    isotropic_u_r.append(af.GetRadialDisplacements(filename))
    isotropic_C.append(af.GetBestFitExponent(filename, FitBounds))

    filename = ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk"
    Fung_u_r.append(af.GetRadialDisplacements(filename))
    Fung_C.append(af.GetBestFitExponent(filename, FitBounds))

# Plot of Fung displacement fields for different length scales
fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.scatter(r/InclusionRadius, Fung_u_r[0]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l = 0.01 r_{inc}$", color="firebrick")
    plt.scatter(r/InclusionRadius, Fung_u_r[5]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l = 0.32 r_{inc}$", color="darkorange")
    plt.scatter(r/InclusionRadius, Fung_u_r[6]/InclusionRadius,
                s=af.MarkerSize, label=r"$l = 0.64 r_{inc}$", color="forestgreen")
    plt.scatter(r/InclusionRadius, Fung_u_r[8]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l = 2.56 r_{inc}$", color="royalblue")
    plt.plot([1., 10.], [0.32, af.ElasticFunc(10.,0.32,1)], color="black", 
             linewidth=2, linestyle="dashed", label="Elasticity")
    
    # Nonlocal slope triangle
    x_start = 1.05
    y_start = 1.08*af.ElasticFunc(x_start, 0.32, 0.52)
    x_end = 2.1
    y_end = 1.08*af.ElasticFunc(x_end, 0.32, 0.52)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.53, y_start*0.82, "-0.52", fontsize=20)

    # Elastic slope triangle
    x_start = 3.9e0
    x_end = 1.65*x_start
    y_start = 4.5e-2
    y_end = 1.65*y_start
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_end, y_start], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.04, y_start*1.08, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([4e-2, 4e-1])
    plt.ylabel(r"$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "FungFDSingleInclusionDisplacements.png", dpi=300)
    plt.close(fig1)

# Plot of isotropic displacement fields for different length scales
fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.scatter(r/InclusionRadius, isotropic_u_r[0]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l = 0.01 r_{inc}$", color="royalblue")
    plt.scatter(r/InclusionRadius, isotropic_u_r[5]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l = 0.32 r_{inc}$", color="mediumpurple")
    plt.scatter(r/InclusionRadius, isotropic_u_r[6]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l = 0.64 r_{inc}$", color="firebrick")
    plt.scatter(r/InclusionRadius, isotropic_u_r[8]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l = 2.56 r_{inc}$", color="darkorange")
    plt.plot([1., 10.], [0.32, af.ElasticFunc(10.,0.32,1)], color="black", 
             linewidth=2, linestyle="dashed", label="Elasticity")
    
    # Nonlocal slope triangle
    x_start = 1.05
    y_start = 1.08*af.ElasticFunc(x_start, 0.32, 0.52)
    x_end = 2.1
    y_end = 1.08*af.ElasticFunc(x_end, 0.32, 0.52)
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.53, y_start*0.82, "-0.52", fontsize=20)

    # Elastic slope triangle
    x_start = 3.9e0
    x_end = 1.65*x_start
    y_start = 4.5e-2
    y_end = 1.65*y_start
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_end, y_start], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.04, y_start*1.08, "-1.0", fontsize=20)

    plt.legend(fontsize=af.FontSize-2, loc="lower left")
    plt.xscale("log")
    plt.xlim([1., 10.])
    plt.xlabel(r"$r / r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([4e-2, 4e-1])
    plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "IsotropicFDSingleInclusionDisplacements.png", dpi=300)
    plt.close(fig2)

# Comparison of Fung micromorphic and isotropic micromorphic exponents
fig3 = plt.figure(figsize=[8,4])
if fig3:
    plt.plot([l/InclusionRadius for l in LengthScales], isotropic_C, marker="s", label="Isotropic",
                color="royalblue", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([l/InclusionRadius for l in LengthScales], Fung_C, marker="^", label="Fung",
                color="navy", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"Normalized Length Scale $(l/r_{inc})$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.xscale("log")
    plt.ylabel(r"Best-Fit Exponent $(n)$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "FungVsIsotropicExponentComparison.png", dpi=300)
    plt.close(fig3)

filename = "../../TotalLagrangianIntegrators/results/FungSingleInclusion.vtk"
affine_file_path = Path(filename)

if affine_file_path.is_file():

    nodes_affine = af.GetArray(filename, "nodes")
    r_affine = af.ConvertNodesToPolarCoordinates(nodes_affine)[:,0]
    u_r_affine = af.GetRadialDisplacements(filename)

    assert r_affine.size == r.size, "Must use same mesh for micromorphic/affine cases"

    # Affine Fung vs micromorphic fung displacement fields
    fig4 = plt.figure(figsize=[8,4])
    if fig4:
        plt.scatter(r_affine/InclusionRadius, u_r_affine/InclusionRadius, 
                    label="Affine Fung", color="firebrick", s=af.MarkerSize)
        plt.scatter(r/InclusionRadius, Fung_u_r[4]/InclusionRadius, 
                    label=r"Micromorphic Fung $(l = 0.16 r_{inc})$", color="darkorange", s=af.MarkerSize)
        plt.plot([1., 10.], [0.32, af.ElasticFunc(10.,0.32,1)], color="black", 
                    linewidth=2, linestyle="dashed", label="Linear Elasticity")
    
        # Elastic slope triangle
        x_start = 2e0
        x_end = 1.8*x_start
        y_start = 6.3e-2
        y_end = 1.8*y_start
        plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
        plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
        plt.plot([x_start, x_end], [y_end, y_start], color="black", linewidth=af.LineWidth)
        plt.text(x_start*1.04, y_start*1.08, "-1.0", fontsize=20)

        plt.legend(fontsize=af.FontSize-2, loc="upper right")
        plt.xscale("log")
        plt.xlim([1., 10.])
        plt.xlabel(r"$r / r_{inc}$", fontsize=af.FontSize+2)
        plt.xticks(fontsize=af.FontSize)
        plt.yscale("log")
        plt.ylim([4e-2, 4e-1])
        plt.ylabel(r"$u_{r} / r_{inc}$", fontsize=af.FontSize+2)
        plt.yticks(fontsize=af.FontSize)
        plt.tight_layout(pad=0.8)
        plt.savefig(af.PlotDirectory + "AffineVsMicromorphicSingleInclusion.png", dpi=300)
        plt.close(fig4)

Eps = []
idxs = [2, 6, 8]
for i in idxs:
    filename = ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk"
    Eps.append(af.Get2DTensorInPolarCoordinates(filename, "Eps"))

# Plot of the radial relative strain (representative of nonaffinity)
fig5 = plt.figure(figsize=[8,4])
if fig5:
    plt.scatter(r/InclusionRadius, Eps[0][0,:], label=r"$l = 0.04 r_{inc}$", 
                color="royalblue", s=af.MarkerSize-6)
    plt.scatter(r/InclusionRadius, Eps[1][0,:], label=r"$l = 0.64 r_{inc}$", 
                color="navy", s=af.MarkerSize-6)
    plt.scatter(r/InclusionRadius, Eps[2][0,:], label=r"$l = 2.56 r_{inc}$", 
                color="rebeccapurple", s=af.MarkerSize-6)
    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylabel(r"Relative Radial Strain $\mathcal{E}_{rr}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "AffineVsMicromorphicDifference.png", dpi=300)
    plt.close(fig5)
