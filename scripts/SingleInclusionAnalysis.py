import numpy as np
import matplotlib.pyplot as plt 
import AuxFuncs as af
from MicromorphicSingleInclusion import ResultDirectory, InclusionRadius, ContractionPercent
from MicromorphicSingleInclusion import LengthScaleIndices, CommandLineIndices
from MicromorphicSingleInclusion import LengthScales, mu, b2, g2 

# Get node data and transform to polar coordinates (all results have the same mesh)
Nodes = af.GetArray(ResultDirectory + "micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(Nodes)[:,0]
r_s = np.sort(r)
ElasticSolution = af.ElasticFunc(r_s, (ContractionPercent/100.0)*InclusionRadius**2, 1.0)

# Fit data out to FitFactor*LengthScale^FitExponent away from the inclusion
FitFactor = 4.
FitExponent = 1.2
FittedBatch = len(g2)-8

# Both b and g indices will pull data from l=0.27r_inc
gIndices = [1, 10, 17] # 3 values of g that show increasing domain propagation
bIndices = [4, 8, 20] # 3 values of b that show different exponents

# Data lists
C_g, C_A, C_b = [], [], []
u_r_g, u_r_A, u_r_b = [], [], []
u_r, u_r_fit = [], []
u_r_match, match_info = [], []
TargetExponent = 0.52

# Get data for scaled g_1 and g2
for ii in range(0, len(g2)):
    for jj in range(0, len(LengthScaleIndices)):

        FileIndex = len(LengthScaleIndices)*ii + jj
        Filename = ResultDirectory + "micromorphic_result_" + str(FileIndex) + ".vtk"
        Displacements = af.GetArray(Filename, "u")
        RadialDisplacements = np.abs(af.GetRadialProjection(Nodes, Displacements))
        FitBounds = [InclusionRadius, InclusionRadius+FitFactor*LengthScales[LengthScaleIndices[jj]]**FitExponent]
        C_g.append(af.FitRegion(af.ElasticFunc, r, RadialDisplacements, FitBounds))
        
        for kk in range(0, len(gIndices)):
            if ii == gIndices[kk] and jj == 2: # Data for l=0.27r_inc
                u_r_g.append(RadialDisplacements / InclusionRadius)
                
        if ii == FittedBatch: # Data for fits
            u_r.append(RadialDisplacements / InclusionRadius)      
            u_r_fit.append(af.ElasticFunc(r_s, C_g[len(LengthScaleIndices)*ii + jj][0], \
                            C_g[len(LengthScaleIndices)*ii + jj][1]) / InclusionRadius)

        if abs(C_g[ii*len(LengthScaleIndices)+jj][1] - TargetExponent) < 0.005:
            u_r_match.append(RadialDisplacements / InclusionRadius)
            match_info.append([0, ii, jj])

# Get data for scaled b_1 and b2
for ii in range(0, len(b2)):
   for jj in range(0, len(LengthScaleIndices)):

        FileIndex = len(LengthScaleIndices)*(len(g2)+ii) + jj
        Filename = ResultDirectory + "micromorphic_result_" + str(FileIndex) + ".vtk"
        Displacements = af.GetArray(Filename, "u")
        RadialDisplacements = np.abs(af.GetRadialProjection(Nodes, Displacements))
        FitBounds = [InclusionRadius, InclusionRadius+FitFactor*LengthScales[LengthScaleIndices[jj]]**FitExponent]
        C_b.append(af.FitRegion(af.ElasticFunc, r, RadialDisplacements, FitBounds))

        for kk in range(0, len(bIndices)):
            if ii == bIndices[kk] and jj == 2: # Data for l=0.27r_inc
                u_r_b.append(RadialDisplacements / InclusionRadius)

        if abs(C_b[ii*len(LengthScaleIndices)+jj][1] - TargetExponent) < 0.005:
            u_r_match.append(RadialDisplacements / InclusionRadius)
            match_info.append([1, ii, jj])

# Get data for comparing lambda-like material parameters (None, A_3, A_4, A_8)
for ii in range(0, len(CommandLineIndices)+1): # +1 added for case with no lambda-like material parameter
    for jj in range(0, len(LengthScales)):

        FileIndex = len(LengthScaleIndices)*(len(g2)+len(b2)) + len(LengthScales)*ii + jj
        Filename = ResultDirectory + "micromorphic_result_" + str(FileIndex) + ".vtk"
        Displacements = af.GetArray(Filename, "u")
        RadialDisplacements = np.abs(af.GetRadialProjection(Nodes, Displacements))
        FitBounds = [InclusionRadius, InclusionRadius+FitFactor*LengthScales[jj]**FitExponent]
        C_A.append(af.FitRegion(af.ElasticFunc, r, RadialDisplacements, FitBounds))

        for kk in range(0, len(LengthScaleIndices)):
            if ii == 0 and jj == LengthScaleIndices[kk]:
                u_r_A.append(RadialDisplacements / InclusionRadius)

        if abs(C_A[ii*len(LengthScales)+jj][1] - TargetExponent) < 0.005:
            u_r_match.append(RadialDisplacements / InclusionRadius)
            match_info.append([2, ii, jj])

# Normalize arrays for plotting
r /= InclusionRadius
r_s /=  InclusionRadius
ElasticSolution /= InclusionRadius
NormalizedLengthScales = [LengthScale/InclusionRadius for LengthScale in LengthScales]

fig1 = plt.figure() # Displacement fields that match the best fit exponent of 0.52
if fig1:
    plt.scatter(r, u_r_match[0], marker="8", s=af.MarkerSize, color="royalblue", label="$g_2/\\mu=0.3, l/r_{inc}=0.52$")
    plt.scatter(r, u_r_match[1], marker="8", s=af.MarkerSize, color="forestgreen", label="$g_2/\\mu=0.5, l/r_{inc}=0.27$")
    plt.plot(r_s, ElasticSolution, linestyle="dashed", color="black", linewidth=af.LineWidth, markersize=af.MarkerSize)

    # Nonlocal slope triangle
    x_start = 1.2e0
    x_end = 2.8e0
    OffsetFactor = 1.06
    C_data_idx = match_info[0][1]*len(LengthScaleIndices)+match_info[0][2]
    y_start = af.ElasticFunc(x_start*InclusionRadius, C_g[C_data_idx][0], C_g[C_data_idx][1])*OffsetFactor/InclusionRadius
    y_end = af.ElasticFunc(x_end*InclusionRadius, C_g[C_data_idx][0], C_g[C_data_idx][1])*OffsetFactor/InclusionRadius
    plt.plot([x_end, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.43, y_start*0.82, f"-{C_g[C_data_idx][1]:.2}", fontsize=20)

    # Elastic slope triangle
    x_start = 1.2e0
    x_end = 2.*x_start
    y_start = 1.12e-2
    y_end = 2.*y_start
    plt.plot([x_start, x_start], [y_start, y_end], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_start, y_start], color="black", linewidth=af.LineWidth)
    plt.plot([x_start, x_end], [y_end, y_start], color="black", linewidth=af.LineWidth)
    plt.text(x_start*1.08, y_start*1.08, "-1.0", fontsize=20)

    plt.legend(loc="lower left", fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlim([1e0, 2e1])
    plt.xlabel("$r/r_{inc}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(ContractionPercent/2000.0), (ContractionPercent/100.0)])
    plt.ylabel("$u_{r}/r_{inc}$", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "MatchedExponentDisplacements.png", dpi=300)
    plt.close(fig1)

fig2 = plt.figure() # Visualization of the effects of g_1 and g2 on the displacement field
if fig2:
    plt.scatter(r, u_r_g[0], marker="8", s=af.MarkerSize, color="saddlebrown", label="$g_2/\\mu=-0.8$")
    plt.scatter(r, u_r_g[1], marker="8", s=af.MarkerSize, color="forestgreen", label="$g_2/\\mu=0$")
    plt.scatter(r, u_r_g[2], marker="8", s=af.MarkerSize, color="peru", label="$g_2/\\mu=0.8$")
    plt.plot(r_s, ElasticSolution, linestyle="dashed", color="black", linewidth=af.LineWidth)

    # Nonlocal slope triangle
    x2_start = 1.3e0
    x2_end = 2.6e0
    OffsetFactor = 1.08
    C_data_idx = gIndices[2]*len(LengthScaleIndices) + 2
    y2_start = af.ElasticFunc(x2_start*InclusionRadius, C_g[C_data_idx][0], C_g[C_data_idx][1])*OffsetFactor/InclusionRadius
    y2_end = af.ElasticFunc(x2_end*InclusionRadius, C_g[C_data_idx][0], C_g[C_data_idx][1])*OffsetFactor/InclusionRadius
    plt.plot([x2_end, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_start], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.text(x2_start*1.4, y2_start*0.85, f"-{C_g[C_data_idx][1]:.2}", fontsize=20)

    # Elastic slope triangle
    x3_start = 4.7e0
    x3_end = 1.8*x3_start
    y3_start = 3.2e-3
    y3_end = 1.8*y3_start
    plt.plot([x3_start, x3_start], [y3_start, y3_end], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_start, y3_start], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_end, y3_start], color="black", linewidth=af.LineWidth)
    plt.text(x3_start*1.08, y3_start*1.12, "-1.0", fontsize=20)

    plt.legend(loc="lower left", fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlim([1e0, 1e1])
    plt.xlabel("$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(ContractionPercent/1000.0), (ContractionPercent/100.0)])
    plt.ylabel("$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "ZoomedDisplacementsg12.png", dpi=400)
    plt.close(fig2)

fig3, ax3 = plt.subplots(3, figsize=[8,8]) # Comparison of the curve fits and data for each length scale
if fig3:
    # Small length scale data and curve fit
    ax3[0].scatter(r, u_r[0], marker="8", s=3, color="royalblue", label="$l/r_{inc}=0.1$")
    ax3[0].plot(r_s, u_r_fit[0], color="navy", label=f"$u_r = ({C_g[FittedBatch*len(LengthScaleIndices)][0]:.2e}) \
                r^{{{-C_g[FittedBatch*len(LengthScaleIndices)][1]:.2}}}$")
    ax3[0].plot(r_s, ElasticSolution, color="black", linestyle="dashed")
    ax3[0].legend(loc=3, fontsize=14)
    ax3[0].set_xscale("log")
    ax3[0].set_xlim([1., 1.+(FitFactor*(LengthScales[LengthScaleIndices[0]]**FitExponent)/InclusionRadius)]) # Normalized
    ax3[0].set_xlabel("$r/r_{inc}$", fontsize=af.FontSize)
    ax3[0].set_yscale("log")
    ax3[0].set_ylim([af.ElasticFunc((InclusionRadius+FitFactor*LengthScales[LengthScaleIndices[0]]**FitExponent), 
                    InclusionRadius*(ContractionPercent/100.0), 1.), (ContractionPercent/100.0)]) # Normalized    
    ax3[0].set_ylabel("$u_r/r_{inc}$", fontsize=af.FontSize)
    ax3[0].tick_params(axis="both", which="major", labelsize=af.FontSize)

    # Medium length scale data and curve fit
    ax3[1].scatter(r, u_r[1], marker="8", s=3, color="limegreen", label="$l/r_{inc}=0.27$")
    ax3[1].plot(r_s, u_r_fit[1], color="darkgreen", label=f"$u_r = ({C_g[FittedBatch*len(LengthScaleIndices)+1][0]:.2e}) \
                r^{{{-C_g[FittedBatch*len(LengthScaleIndices)+1][1]:.2}}}$")
    ax3[1].plot(r_s, ElasticSolution, color="black", linestyle="dashed")
    ax3[1].legend(loc=3, fontsize=14)
    ax3[1].set_xscale("log")
    ax3[1].set_xlim([1., 1.+(FitFactor*(LengthScales[LengthScaleIndices[1]]**FitExponent)/InclusionRadius)]) # Normalized 
    ax3[1].set_xlabel("$r/r_{inc}$", fontsize=af.FontSize)
    ax3[1].set_yscale("log")
    ax3[1].set_ylim([af.ElasticFunc((InclusionRadius+FitFactor*LengthScales[LengthScaleIndices[1]]**FitExponent), 
                    InclusionRadius*(ContractionPercent/100.0), 1.), (ContractionPercent/100.0)]) # Normalized
    ax3[1].set_ylabel("$u_r/r_{inc}$", fontsize=af.FontSize)
    ax3[1].tick_params(axis="both", which="major", labelsize=af.FontSize)

    # Large length scale data and curve fit
    ax3[2].scatter(r, u_r[2], marker="8", s=3, color="mediumpurple", label="$l/r_{inc}=0.52$")
    ax3[2].plot(r_s, u_r_fit[2], color="rebeccapurple", label=f"$u_r = ({C_g[FittedBatch*len(LengthScaleIndices)+2][0]:.2e}) \
                r^{{{-C_g[FittedBatch*len(LengthScaleIndices)+2][1]:.2}}}$")
    ax3[2].plot(r_s, ElasticSolution, color="black", linestyle="dashed")
    ax3[2].legend(loc=3, fontsize=14)
    ax3[2].set_xscale("log")
    ax3[2].set_xlim([1., 1.+(FitFactor*(LengthScales[LengthScaleIndices[2]]**FitExponent)/InclusionRadius)]) # Normalized
    ax3[2].set_xlabel("$r/r_{inc}$", fontsize=af.FontSize)
    ax3[2].set_yscale("log")
    ax3[2].set_ylim([af.ElasticFunc((InclusionRadius+FitFactor*LengthScales[LengthScaleIndices[2]]**FitExponent), 
                    InclusionRadius*(ContractionPercent/100.), 1.), (ContractionPercent/100.0)]) # Normalized
    ax3[2].set_ylabel("$u_r/r_{inc}$", fontsize=af.FontSize)
    ax3[2].tick_params(axis="both", which="major", labelsize=af.FontSize)

    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "ZoomedFitsg12.png", dpi=300)
    plt.close(fig3)

fig4 = plt.figure() # Best fit exponents as a function of g2/mu and g_1/lambda
if fig4:
    plt.plot([val/mu for val in g2], [C_g[3*ii][1] for ii in range(0, len(g2))], 
             color="peru", label="$l/r_{inc}=0.1$", marker="^", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([val/mu for val in g2], [C_g[3*ii+1][1] for ii in range(0, len(g2))], 
             color="firebrick", label="$l/r_{inc}=0.27$", marker="s", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([val/mu for val in g2], [C_g[3*ii+2][1] for ii in range(0, len(g2))], 
             color="saddlebrown", label="$l/r_{inc}=0.52$", marker="o", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([-0.96, 0.96], [1., 1.], linestyle="dashed", color="black", linewidth=af.LineWidth)
    plt.legend(fontsize=af.FontSize, loc="center right", bbox_to_anchor=(1.,0.75))
    plt.xlim([-0.96, 0.96])
    plt.xlabel("$g_2/\\mu$ and $g_1/\\lambda$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.ylim([0.38, 1.02])
    plt.ylabel("$n$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "BestFitExponentsg12.png", dpi=300)
    plt.close(fig4)

fig5 = plt.figure() # Visualization of the effects of b_1 and b2 on the displacement field
if fig5:
    plt.scatter(r, u_r_b[0], marker="8", s=af.MarkerSize, color="royalblue", label="$b_2/2\\mu=1$")
    plt.scatter(r, u_r_b[1], marker="8", s=af.MarkerSize, color="forestgreen", label="$b_2/2\\mu=2$")
    plt.scatter(r, u_r_b[2], marker="8", s=af.MarkerSize, color="mediumpurple", label="$b_2/2\\mu=5$")
    plt.plot(r_s, ElasticSolution, linestyle="dashed", color="black", linewidth=af.LineWidth)

    # Nonlocal slope triangle
    x2_start = 1.08e0
    x2_end = 1.3e0
    OffsetFactor = 1.015
    C_data_idx = bIndices[2]*len(LengthScaleIndices)+2
    y2_start = af.ElasticFunc(x2_start*InclusionRadius, C_b[C_data_idx][0], C_b[C_data_idx][1])*OffsetFactor/InclusionRadius
    y2_end = af.ElasticFunc(x2_end*InclusionRadius, C_b[C_data_idx][0], C_b[C_data_idx][1])*OffsetFactor/InclusionRadius
    plt.plot([x2_end, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_start], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.text(1.09*x2_start, 0.972*y2_start, f"-{C_b[C_data_idx][1]:.2}", fontsize=20)

    # Elastic slope triangle
    x3_start = 1.03e0
    x3_end = 1.14*x3_start
    y3_start = 2.5e-2
    y3_end = 1.14*y3_start
    plt.plot([x3_start, x3_start], [y3_start, y3_end], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_start, y3_start], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_end, y3_start], color="black", linewidth=af.LineWidth)
    plt.text(x3_start*1.01, y3_start*1.01, "-1.0", fontsize=20)

    plt.legend(loc="lower left", fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlim([1e0, 2e0])
    plt.xlabel("$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(ContractionPercent/150.), (ContractionPercent/100.)])
    plt.ylabel("$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "ZoomedDisplacementsb12.png", dpi=400)
    plt.close(fig5)

fig6 = plt.figure() # Best fit exponents as a function of b_1/lambda and b2/2mu
if fig6:
    plt.plot([val/(2.*mu) for val in b2], [C_b[3*ii][1] for ii in range(0, len(b2))], 
                color="peru", label="$l/r_{inc}=0.1$", marker="^", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([val/(2.*mu) for val in b2], [C_b[3*ii+1][1] for ii in range(0, len(b2))], 
                color="firebrick", label="$l/r_{inc}=0.27$", marker="s", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([val/(2.*mu) for val in b2], [C_b[3*ii+2][1] for ii in range(0, len(b2))], 
                color="saddlebrown", label="$l/r_{inc}=0.52$", marker="o", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([-0.15, 5.2], [1., 1.], linestyle="dashed", color="black", linewidth=af.LineWidth)
    plt.legend(fontsize=af.FontSize, loc="center right", bbox_to_anchor=(1.,0.75))
    plt.xlim([-0.15, 5.2])
    plt.xlabel("$b_2/2\\mu$ and $b_1/\\lambda$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.ylim([0.28, 1.02])
    plt.ylabel("$n$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "BestFitExponentsb12.png", dpi=300)
    plt.close(fig6)

fig7 = plt.figure() # Visualization of the effects of length scale on the displacement field
if fig7:
    plt.scatter(r, u_r_A[0], marker="8", s=af.MarkerSize, color="royalblue", label="$l/r_{inc}=0.1$")
    plt.scatter(r, u_r_A[1], marker="8", s=af.MarkerSize, color="firebrick", label="$l/r_{inc}=0.27$")
    plt.scatter(r, u_r_A[2], marker="8", s=af.MarkerSize, color="mediumpurple", label="$l/r_{inc}=0.52$")
    plt.plot(r_s, ElasticSolution, linestyle="dashed", color="black", linewidth=af.LineWidth)

    # Nonlocal slope triangle
    x2_start = 1.1e0
    x2_end = 1.5e0
    OffsetFactor = 1.03
    C_data_idx = LengthScaleIndices[2]
    y2_start = af.ElasticFunc(x2_start*InclusionRadius, C_A[C_data_idx][0], C_A[C_data_idx][1])*OffsetFactor/InclusionRadius
    y2_end = af.ElasticFunc(x2_end*InclusionRadius, C_A[C_data_idx][0], C_A[C_data_idx][1])*OffsetFactor/InclusionRadius
    plt.plot([x2_end, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_start], color="black", linewidth=af.LineWidth)
    plt.plot([x2_start, x2_end], [y2_start, y2_end], color="black", linewidth=af.LineWidth)
    plt.text(x2_start*1.15, y2_start*0.93, f"-{C_A[C_data_idx][1]:.2}", fontsize=20)

    # Elastic slope triangle
    x3_start = 1.1e0
    x3_end = 1.28*x3_start
    y3_start = 2.05e-2
    y3_end = 1.28*y3_start
    plt.plot([x3_start, x3_start], [y3_start, y3_end], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_start, y3_start], color="black", linewidth=af.LineWidth)
    plt.plot([x3_start, x3_end], [y3_end, y3_start], color="black", linewidth=af.LineWidth)
    plt.text(x3_start*1.02, y3_start*1.03, "-1.0", fontsize=20)

    plt.legend(loc="lower left", fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlim([1e0, 3e0])
    plt.xlabel("$r/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.ylim([(ContractionPercent/300.), (ContractionPercent/100.)])
    plt.ylabel("$u_{r}/r_{inc}$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "ZoomedDisplacementsA348.png", dpi=400)
    plt.close(fig7)

fig8 = plt.figure() # Best fit exponents a function of A_3, A_4, A_8, and A_10 (single internal lengthscale)
if fig8:
    plt.plot(NormalizedLengthScales, [C_A[ii][1] for ii in range(0,len(LengthScales))], 
             color="mediumpurple", label="$A_3$", marker="8", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot(NormalizedLengthScales, [C_A[len(LengthScales)+ii][1] for ii in range(0, len(LengthScales))], 
             color="navy", label="$A_4$", marker="s", markersize=af.MarkerSize+1, linewidth=af.LineWidth+1)
    plt.plot(NormalizedLengthScales, [C_A[2*len(LengthScales)+ii][1] for ii in range(0, len(LengthScales))], 
             color="royalblue", label="$A_8$", marker="^", markersize=af.MarkerSize-1, linewidth=af.LineWidth-1)
    plt.plot(NormalizedLengthScales, [C_A[3*len(LengthScales)+ii][1] for ii in range(0, len(LengthScales))], 
                color="firebrick", label="None", marker="o", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot([8e-2, 1.2e1], [1., 1.], linestyle="dashed", color="black", linewidth=af.LineWidth)
    plt.legend(fontsize=af.FontSize, loc="lower left")
    plt.xlim([8e-2, 1.2e1])
    plt.xlabel("$l/r_{inc}$", fontsize=af.FontSize+2)
    plt.xticks(fontsize=af.FontSize)
    plt.xscale("log")
    plt.ylabel("$n$", fontsize=af.FontSize+2)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "BestFitExponentsA348.png", dpi=300)
    plt.close(fig8)
