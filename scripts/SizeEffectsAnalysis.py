import matplotlib.pyplot as plt
import AuxFuncs as af
from MicromorphicSizeEffects import EqForce, EqDisplacement, EqModulus
from MicromorphicSizeEffects import SizeRatios, ResultDirectory, main

main() # Get the MFEM results

# Compute effective moduli 
MicromorphicEdgeDisplacements = af.PopulateListFromFile(ResultDirectory + "u_micromorphic.txt")
MicromorphicEdgeForces = af.PopulateListFromFile(ResultDirectory + "f_micromorphic.txt")
MicromorphicForceModulusRatio = [(EqForce/u)/EqModulus for u in MicromorphicEdgeDisplacements]
MicromorphicDisplacementModulusRatio = [(f/EqDisplacement)/EqModulus for f in MicromorphicEdgeForces]

fig1 = plt.figure() # Convergence of Voigt and Reuss bounds
if fig1:
    plt.plot(SizeRatios, MicromorphicDisplacementModulusRatio, color="firebrick", 
                label="Voigt Bound", marker="s", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.plot(SizeRatios, MicromorphicForceModulusRatio, color="mediumpurple", 
                label="Reuss Bound", marker="o", markersize=af.MarkerSize, linewidth=af.LineWidth)
    plt.legend(fontsize=af.FontSize)
    plt.xscale("log")
    plt.xlabel("$L/l_s$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("$E/E_0$", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "UniaxialExtensionSizeEffectBounds.png", dpi=300)
    plt.close(fig1)
    