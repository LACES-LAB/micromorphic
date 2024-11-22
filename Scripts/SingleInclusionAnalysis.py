import numpy as np
import matplotlib.pyplot as plt 
import AuxFuncs as af
from MicromorphicSingleInclusion import InclusionRadius, ContractionPercent
from MicromorphicSingleInclusion import ResultDirectory, LengthScale, c1, Mu

# Get node data and transform to polar coordinates (all results have the same mesh)
Nodes = af.GetArray(ResultDirectory + "micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(Nodes)[:,0]
r_s = np.sort(r)
ElasticSolution = af.ElasticFunc(r_s, (ContractionPercent/100.0)*InclusionRadius**2, 1.0)
FitFactor = 20. # Fit out to r/r_inc = FitFactor

# Inclusion radius and +/- deg to slice data from
SliceWidth = 4.0
idxs = af.GetIndiciesInSlice(af.ConvertNodesToPolarCoordinates(Nodes), SliceWidth)
outer_idxs = af.GetIndiciesInRing(0.00101, 10., r[idxs])

# Get displacement and strain fields
u_r, C, u_r_fit = [], [], []
e, e_sym, e_asym = [], [], []
for ii in range(0, len(c1)):
    for jj in range(0, len(LengthScale)):
        
        # Get displacements and fit out to 20 times the length scale
        Filename = ResultDirectory + "micromorphic_result_" + str(len(LengthScale)*ii + jj) + ".vtk"
        Displacements = af.GetArray(Filename, "u")
        RadialDisplacements = np.abs(af.GetRadialProjection(Nodes, Displacements))
        C.append(af.FitRegion(af.ElasticFunc, r, RadialDisplacements,
                              [InclusionRadius, InclusionRadius+FitFactor*LengthScale[jj]]))
        
        if ii == int(len(c1)-2): 
            u_r.append(RadialDisplacements / InclusionRadius) # Append normalized displacements
            u_r_fit.append(af.ElasticFunc(r_s, C[len(LengthScale)*ii + jj][0], 
                                          C[len(LengthScale)*ii + jj][1]) / InclusionRadius) # Append normalized fit 
            e.append(af.GetArray(Filename, "e"))
            e_sym.append(np.vstack((e[jj][:,0], (e[jj][:,1] + e[jj][:,3])/2., (e[jj][:,1] + e[jj][:,3])/2., e[jj][:,4])))
            e_asym.append(np.vstack(((e[jj][:,0] - e[jj][:,0]), (e[jj][:,1] - e[jj][:,3])/2., 
                                    (e[jj][:,3] - e[jj][:,1])/2., (e[jj][:,4] - e[jj][:,4]))))

# Normalize arrays for plotting
r /= InclusionRadius
r_s /=  InclusionRadius
ElasticSolution /= InclusionRadius

FontSize = 16
MarkerSize = 10
LineWidth = 3.0

fig1 = plt.figure() # Far field displacements for different length scales
if fig1:
    plt.scatter(r, u_r[0], marker="8", s=MarkerSize, color="royalblue", label="$l/r_{inc}=0.1$")
    plt.scatter(r, u_r[1], marker="8", s=MarkerSize, color="forestgreen", label="$l/r_{inc}=0.28$")
    plt.scatter(r, u_r[2], marker="8", s=MarkerSize, color="mediumpurple", label="$l/r_{inc}=1.0$")
    plt.plot(r_s, ElasticSolution, linestyle="dashed", color="black", linewidth=LineWidth, markersize=MarkerSize)

    # Slope Triangle
    x1_start = 1e2
    x1_end = 5.*x1_start
    y1_start = 4e-5
    y1_end = 5.*y1_start
    plt.plot([x1_start, x1_start], [y1_start, y1_end], color="black", linewidth=LineWidth)
    plt.plot([x1_start, x1_end], [y1_start, y1_start], color="black", linewidth=LineWidth)
    plt.plot([x1_start, x1_end], [y1_end, y1_start], color="black", linewidth=LineWidth)
    plt.text(x1_start*1.2, y1_start*1.3, "-1.0", fontsize=20)

    plt.legend(loc="lower left", fontsize=FontSize)
    plt.xscale("log")
    plt.xlim([1e0, 1e3])
    plt.xlabel("$r/r_{inc}$", fontsize=FontSize)
    plt.xticks(fontsize=FontSize)
    plt.yscale("log")
    plt.ylim([(ContractionPercent/100.0)*1e-3, (ContractionPercent/100.0)])
    plt.ylabel("$u_{r}/r_{inc}$", fontsize=FontSize)
    plt.yticks(fontsize=FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "SingleInclusionFarFieldDisplacements.png", dpi=300)
    plt.close(fig1)

fig2 = plt.figure() # Slope of two different regions (plot is zoomed)
if fig2:
    plt.scatter(r, u_r[0], marker="8", s=MarkerSize, color="royalblue", label="$l/r_{inc}=0.1$")
    plt.scatter(r, u_r[1], marker="8", s=MarkerSize, color="forestgreen", label="$l/r_{inc}=0.28$")
    plt.scatter(r, u_r[2], marker="8", s=MarkerSize, color="mediumpurple", label="$l/r_{inc}=1.0$")
    plt.plot(r_s, ElasticSolution, linestyle="dashed", color="black", linewidth=LineWidth)

    # Top slope triangle
    x2_start = 1.5e0
    x2_end = 4e0
    OffsetFactor = 1.1
    y2_start = af.ElasticFunc(x2_start*InclusionRadius, C[len(C)-4][0], C[int(len(C)-4)][1])*OffsetFactor/InclusionRadius
    y2_end = af.ElasticFunc(x2_end*InclusionRadius, C[len(C)-4][0], C[int(len(C)-4)][1])*OffsetFactor/InclusionRadius
    plt.plot([x2_end, x2_end], [y2_start, y2_end], color="black", linewidth=LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_start], color="black", linewidth=LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_end], color="black", linewidth=LineWidth)
    plt.text(x2_start*1.67, y2_start*0.79, f"-{C[len(C)-4][1]:.2}", fontsize=20)

    # Bottom slope triangle (elastic)
    x3_start = 7e0
    x3_end = 2.*x3_start
    y3_start = 1.7e-3
    y3_end = 2.*y3_start
    plt.plot([x3_start, x3_start], [y3_start, y3_end], color="black", linewidth=LineWidth)
    plt.plot([x3_start, x3_end], [y3_start, y3_start], color="black", linewidth=LineWidth)
    plt.plot([x3_start, x3_end], [y3_end, y3_start], color="black", linewidth=LineWidth)
    plt.text(x3_start*1.08, y3_start*1.12, "-1.0", fontsize=20)

    plt.legend(loc="lower left", fontsize=FontSize)
    plt.xscale("log")
    plt.xlim([1e0, 2e1])
    plt.xlabel("$r/r_{inc}$", fontsize=FontSize+2)
    plt.xticks(fontsize=FontSize)
    plt.yscale("log")
    plt.ylim([(ContractionPercent/2000.0), (ContractionPercent/100.0)])
    plt.ylabel("$u_{r}/r_{inc}$", fontsize=FontSize+2)
    plt.yticks(fontsize=FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "SingleInclusionZoomedDisplacements.png", dpi=400)
    plt.close(fig2)

fig3, ax3 = plt.subplots(3, figsize=[8,8]) # Comparison of the curve fits and data for each length scale
if not fig3:
    # Small length scale data and curve fit
    ax3[0].scatter(r, u_r[0], marker="8", s=3, color="royalblue", label="$l/r_{inc}=0.1$")
    ax3[0].plot(r_s, u_r_fit[0], color="navy", label=f"$u_r = ({C[int(3*len(c1)-3)][0]:.3e}) \
                r^{{{-C[int(3*len(c1)-3)][1]:.3}}}$")
    ax3[0].plot(r_s, ElasticSolution, color="black", linestyle="dashed")
    ax3[0].legend(loc=3, fontsize=14)
    ax3[0].set_xscale("log")
    ax3[0].set_xlim([1., 1.+(FitFactor*(LengthScale[0]/InclusionRadius))]) # Normalized
    ax3[0].set_xlabel("$r/r_{inc}$", fontsize=FontSize)
    ax3[0].set_yscale("log")
    ax3[0].set_ylim([af.ElasticFunc((InclusionRadius+FitFactor*LengthScale[0]), 
                    InclusionRadius*(ContractionPercent/100.0), 1.), 
                    (ContractionPercent/100.0)]) # Normalized
    ax3[0].set_ylabel("$u_r/r_{inc}$", fontsize=FontSize)
    ax3[0].tick_params(axis="both", which="both", labelsize=FontSize)

    # Medium length scale data and curve fit
    ax3[1].scatter(r, u_r[1], marker="8", s=3, color="limegreen", label="$l/r_{inc}=0.28$")
    ax3[1].plot(r_s, u_r_fit[1], color="darkgreen", label=f"$u_r = ({C[int(3*len(c1)-2)][0]:.3e}) \
                r^{{{-C[int(3*len(c1)-2)][1]:.3}}}$")
    ax3[1].plot(r_s, ElasticSolution, color="black", linestyle="dashed")
    ax3[1].legend(loc=3, fontsize=14)
    ax3[1].set_xscale("log")
    ax3[1].set_xlim([1., 1.+(FitFactor*(LengthScale[1]/InclusionRadius))]) # Normaalized 
    ax3[1].set_xlabel("$r/r_{inc}$", fontsize=FontSize)
    ax3[1].set_yscale("log")
    ax3[1].set_ylim([af.ElasticFunc((InclusionRadius+FitFactor*LengthScale[1]), 
                    InclusionRadius*(ContractionPercent/100.0), 1.), 
                    (ContractionPercent/100.0)]) # Normalized
    ax3[1].set_ylabel("$u_r/r_{inc}$", fontsize=FontSize)
    ax3[1].tick_params(axis="both", which="both", labelsize=FontSize)

    # Large length scale data and curve fit
    ax3[2].scatter(r, u_r[2], marker="8", s=3, color="mediumpurple", label="$l/r_{inc}=1.0$")
    ax3[2].plot(r_s, u_r_fit[2], color="rebeccapurple", label=f"$u_r = ({C[int(3*len(c1)-1)][0]:.3e}) \
                r^{{{-C[int(3*len(c1)-1)][1]:.3}}}$")
    ax3[2].plot(r_s, ElasticSolution, color="black", linestyle="dashed")
    ax3[2].legend(loc=3, fontsize=14)
    ax3[2].set_xscale("log")
    ax3[2].set_xlim([1., 1.+(FitFactor*(LengthScale[2]/InclusionRadius))]) # Normalized
    ax3[2].set_xlabel("$r/r_{inc}$", fontsize=FontSize)
    ax3[2].set_yscale("log")
    ax3[2].set_ylim([af.ElasticFunc((InclusionRadius+FitFactor*LengthScale[2]), 
                    InclusionRadius*(ContractionPercent/100.), 1.),
                    (ContractionPercent/100.0)]) # Normalized
    ax3[2].set_ylabel("$u_r/r_{inc}$", fontsize=FontSize)
    ax3[2].tick_params(axis="both", which="both", labelsize=FontSize)

    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "SingleInclusionZoomedFits.png", dpi=300)
    plt.close(fig3)

fig4 = plt.figure() # Best fit exponents as a function of c1/Mu and c2/Lambda
if fig4:
    plt.plot([val/Mu for val in c1], [C[3*ii][1] for ii in range(0, len(c1))], 
             color="royalblue", label="$l/r_{inc}=0.1$", marker="^", markersize=MarkerSize, linewidth=LineWidth)
    plt.plot([val/Mu for val in c1], [C[3*ii+1][1] for ii in range(0, len(c1))], 
             color="forestgreen", label="$l/r_{inc}=0.28$", marker="s", markersize=MarkerSize, linewidth=LineWidth)
    plt.plot([val/Mu for val in c1], [C[3*ii+2][1] for ii in range(0, len(c1))], 
             color="mediumpurple", label="$l/r_{inc}=1.0$", marker="o", markersize=MarkerSize, linewidth=LineWidth)
    plt.plot([-1., 1], [1., 1.], linestyle="dashed", color="black", linewidth=LineWidth)
    plt.legend(fontsize=FontSize, loc="lower left")
    plt.xlim([-0.93, 0.93])
    plt.xlabel("$c_1/\\mu$ and $c_2/\\lambda$", fontsize=FontSize+2)
    plt.xticks(fontsize=FontSize)
    plt.ylim([0.41, 1.02])
    plt.ylabel("$n$", fontsize=FontSize+2)
    plt.yticks(fontsize=FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "SingleInclusionBestFitExponents.png", dpi=300)
    plt.close(fig4)

fig5 = plt.figure() # Plot of e_{11} for different length scales
if not fig5:
    plt.scatter(r[idxs][outer_idxs], e[0][idxs,0][outer_idxs], marker="8", 
                s=3, color="royalblue", label="$l/r_{inc}=0.1$")
    plt.scatter(r[idxs][outer_idxs], e[1][idxs,0][outer_idxs], marker="8", 
                s=3, color="forestgreen", label="$l/r_{inc}=0.28$")
    plt.scatter(r[idxs][outer_idxs], e[2][idxs,0][outer_idxs], marker="8", 
                s=3, color="mediumpurple", label="$l/r_{inc}=1.0$")
    plt.plot([1e-1, 1e5], [0., 0.], linestyle="dashed", color="black")
    plt.legend(loc=1, fontsize=FontSize)
    plt.xlim([9e-1, 2e2])
    plt.xscale("log")
    plt.xlabel("$r/r_{inc}$", fontsize=FontSize+2)
    plt.xticks(fontsize=FontSize)
    plt.ylabel("$e_{11}$", fontsize=FontSize+2)
    plt.yticks(fontsize=FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "SingleInclusionCoupleStrains.png", dpi=300)
    plt.close(fig5)
