import matplotlib.pyplot as plt
import AuxFuncs as af
from MicromorphicWeakBC import ResultDirectory
from UnitSquareMesh import NumberOfElements
from math import sqrt

ElementEdgeSize = [1./sqrt(val) for val in NumberOfElements]
PhiBoundaryValues = af.PopulateListFromFile(ResultDirectory + "weak_bc_phi_value.txt")

fig1 = plt.figure()
plt.plot(ElementEdgeSize, PhiBoundaryValues, marker="8", color="firebrick", 
            linewidth=af.LineWidth, markersize=af.MarkerSize, label="Weak Imposition")
plt.plot([2.*ElementEdgeSize[0], ElementEdgeSize[-1]/2.], [0.001, 0.001], color="royalblue", 
         linestyle="dashed", linewidth=af.LineWidth, label="Exact Value")
plt.legend(fontsize=af.FontSize)
plt.xlabel("Element Size on Boundary", fontsize=af.FontSize)
plt.xlim([0.3, 0.007])
plt.xticks(fontsize=af.FontSize)
plt.xscale("log")
plt.ylabel("$\\phi_{11}$", fontsize=af.FontSize)
plt.yticks(fontsize=af.FontSize)
plt.tight_layout(pad=0.8)
plt.savefig(af.PlotDirectory + "WeakBCValueConvergence.png", dpi=300)
plt.close(fig1)
