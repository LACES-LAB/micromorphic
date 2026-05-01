import numpy as np
import matplotlib.pyplot as plt 
import AuxFuncs as af
from SingleInclusionMesh import InclusionRadius
from MicromorphicFungFDSingleInclusion import ResultDirectory, LengthScales
from pathlib import Path

def GetAndFitDisplacements(filename, FitBounds, u_list, C_list):
    u_r = np.abs(af.GetRadialProjection(nodes, af.GetArray(filename, "u")))
    u_list.append(u_r)
    C_list.append(af.FitRegion(af.ElasticFunc, r, u_r, FitBounds)[1])
    return None

# Mesh data
nodes = af.GetArray(ResultDirectory + "FD_micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(nodes)[:,0]

isotropic_u_r, isotropic_C = [], [] # Isotropic data
Fung_u_r, Fung_C = [], [] # Fung data

FitFactor = 4. # Fit data out to FitFactor*LengthScale (Notbohm function)

for i in range(0,len(LengthScales)):

    FitBounds = [InclusionRadius, InclusionRadius+FitFactor*LengthScales[i]]
    
    isotropic_filename = ResultDirectory + "FD_micromorphic_result_" + str(i) + ".vtk"
    GetAndFitDisplacements(isotropic_filename, FitBounds, isotropic_u_r, isotropic_C)

    Fung_filename = ResultDirectory + "Fung_FD_micromorphic_result_" + str(i) + ".vtk"
    GetAndFitDisplacements(Fung_filename, FitBounds, Fung_u_r, Fung_C)

# Plot of Fung displacement fields for different length scales
fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.scatter(r/InclusionRadius, Fung_u_r[0]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=r_{inc}/4$", color="firebrick")
    plt.scatter(r/InclusionRadius, Fung_u_r[1]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=r_{inc}/2$", color="darkorange")
    plt.scatter(r/InclusionRadius, Fung_u_r[3]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=r_{inc}$", color="forestgreen")
    plt.scatter(r/InclusionRadius, Fung_u_r[7]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=2r_{inc}$", color="royalblue")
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
    plt.savefig("../results/Plots/FungFDSingleInclusionDisplacements.png", dpi=300)
    plt.close(fig1)

# Plot of isotropic displacement fields for different length scales
fig2 = plt.figure(figsize=[8,4])
if fig2:
    plt.scatter(r/InclusionRadius, isotropic_u_r[0]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=r_{inc}/4$", color="firebrick")
    plt.scatter(r/InclusionRadius, isotropic_u_r[1]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=r_{inc}/2$", color="darkorange")
    plt.scatter(r/InclusionRadius, isotropic_u_r[3]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=r_{inc}$", color="forestgreen")
    plt.scatter(r/InclusionRadius, isotropic_u_r[7]/InclusionRadius, 
                s=af.MarkerSize, label=r"$l=2r_{inc}$", color="royalblue")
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
    plt.savefig("../results/Plots/IsotropicFDSingleInclusionDisplacements.png", dpi=300)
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
    plt.ylabel(r"Best-Fit Exponent $(n)$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig("../results/Plots/FungVsIsotropicExponentComparison.png", dpi=300)
    plt.close(fig3)

filename = "../../TotalLagrangianIntegrators/results/FungSingleInclusion.vtk"
affine_file_path = Path(filename)

if affine_file_path.is_file():

    # Affine data for single inclusion
    nodes_affine = af.GetArray(filename, "nodes")
    r_affine = af.ConvertNodesToPolarCoordinates(nodes_affine)[:,0]
    u_affine = af.GetArray(filename, "u")
    u_r_affine = np.abs(af.GetRadialProjection(nodes_affine, u_affine))

    # Micromorphic data for single inclusion
    ls_idx = 0
    filename = "../results/SingleInclusion/FD_micromorphic_result_" + str(ls_idx) + ".vtk"
    nodes_micromorphic = af.GetArray(filename, "nodes")
    r_micromorphic = af.ConvertNodesToPolarCoordinates(nodes_micromorphic)[:,0]
    u_micromorphic = af.GetArray(filename, "u")
    u_r_micromorphic = np.abs(af.GetRadialProjection(nodes_micromorphic, u_micromorphic))

    # Affine Fung vs micromorphic fung displacement fields
    fig4 = plt.figure(figsize=[8,4])
    if fig4:
        plt.scatter(r_affine/InclusionRadius, u_r_affine/InclusionRadius, 
                    label="Affine Fung", color="firebrick", s=af.MarkerSize)
        plt.scatter(r_micromorphic/InclusionRadius, u_r_micromorphic/InclusionRadius, 
                    label="Micromorphic Fung", color="darkorange", s=af.MarkerSize)
        plt.plot([1., 10.], [0.32, af.ElasticFunc(10.,0.32,1)], color="black", 
                    linewidth=2, linestyle="dashed", label="Elasticity")
    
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
        plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
        plt.xticks(fontsize=af.FontSize)
        plt.yscale("log")
        plt.ylim([4e-2, 4e-1])
        plt.ylabel(r"$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
        plt.yticks(fontsize=af.FontSize)
        plt.tight_layout(pad=0.8)
        plt.savefig(af.PlotDirectory + "AffineVsMicromorphicSingleInclusion.png", dpi=300)
        plt.close(fig4)

    # Compute difference (only works if same mesh was used for both results)
    if u_r_affine.size == u_r_micromorphic.size:

        nonzero_idxs = np.nonzero(u_r_affine) # All displacments except for far field boundary
        u_r_rel_diff = np.abs((u_r_micromorphic[nonzero_idxs] \
                               - u_r_affine[nonzero_idxs])/u_r_affine[nonzero_idxs])

        fig5 = plt.figure(figsize=[8,4])
        if fig5:
            plt.scatter(r_affine[nonzero_idxs]/InclusionRadius, u_r_rel_diff/InclusionRadius, 
                        color="navy", s=af.MarkerSize)
            plt.xscale("log")
            plt.xlabel(r"$r/r_{inc}$", fontsize=af.FontSize+2)
            plt.xticks(fontsize=af.FontSize)
            plt.yscale("log")
            plt.ylabel(r"$|u_{m} -u_{a}|/|u_{a}|$", fontsize=af.FontSize+2)
            plt.yticks(fontsize=af.FontSize)
            plt.tight_layout(pad=0.8)
            plt.savefig(af.PlotDirectory + "AffineVsMicromorphicDifference.png", dpi=300)
            plt.close(fig5)
