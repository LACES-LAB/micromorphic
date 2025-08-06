import AuxFuncs as af
import numpy as np
import matplotlib.pyplot as plt
from MicromorphicSensitivities import ResultDirectory, E, LengthScale, main

main() # Get MFEM sensitivity data

# Get baseline information (no perturbations)
Nodes = af.GetArray(ResultDirectory + "micromorphic_result_0.vtk", "nodes")
r = af.ConvertNodesToPolarCoordinates(Nodes)[:,0]
BaselineDisplacements = af.GetArray(ResultDirectory + "micromorphic_result_0.vtk", "u")
BaselineRadialDisplacements = np.abs(af.GetRadialProjection(Nodes, BaselineDisplacements))
int_d_b = np.sum(BaselineRadialDisplacements)

DnDp = []
for ii in range(0,18): # Loop over all material properties

    if ii <= 6:
        perturbation = E/10. # 10 % perturbation
    elif ii > 6:
        perturbation = (E*LengthScale**2)/10. # 10 % perturbation adjusted for length scale

    Filename = ResultDirectory + "micromorphic_result_" + str(ii + 1) + ".vtk"
    Displacements = af.GetArray(Filename, "u")
    RadialDisplacements = np.abs(af.GetRadialProjection(Nodes, Displacements))
    int_d = np.sum(RadialDisplacements)

    # Absolute values for log plot
    if ii <= 6:
        DnDp.append(np.abs((int_d-int_d_b)/perturbation))
    elif ii > 6:
        DnDp.append(np.abs(((int_d-int_d_b)*LengthScale**2)/perturbation))

MatProps = ["$\\mu$", "$\\lambda$", "$b_1$", "$b_2$", "$b_3$", "$g_1$", "$g_2$", 
            "$A_1$", "$A_2$", "$A_3$", "$A_4$", "$A_5$", "$A_8$", "$A_{10}$", 
            "$A_{11}$", "$A_{13}$", "$A_{14}$", "$A_{15}$"]

fig1 = plt.figure() # Sensitivities of the best-fit exponent to changes in material properties
if fig1:
    plt.bar(MatProps, DnDp, color="royalblue")
    plt.xlabel("Material Properties", fontsize=af.FontSize)
    plt.ylabel("Sensitivity", fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "ModelSensitivities.png", dpi=300)
    plt.close(fig1)
    