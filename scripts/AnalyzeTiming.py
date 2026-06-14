import AuxFuncs as af
from MicromorphicFungFDUniaxialExtension import ResultDirectory, strains
import matplotlib.pyplot as plt
from numpy import argsort

isotropic_micromorphic_data = af.GetCSVFile(ResultDirectory + "isotropic_solve_time.csv")
isotropic_micromorphic_indices = argsort(isotropic_micromorphic_data[:,0]) 

Fung_micromorphic_data = af.GetCSVFile(ResultDirectory + "Fung_solve_time.csv")
Fung_micromorphic_indices = argsort(Fung_micromorphic_data[:,0])

Fung_affine_filename = "../../affine/results/solve_time.csv"
affine_exists = af.CheckExistence(Fung_affine_filename)

if affine_exists:
    Fung_affine_data = af.GetCSVFile(Fung_affine_filename)
    Fung_affine_indices = argsort(Fung_affine_data[:,0])

fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(strains, isotropic_micromorphic_data[isotropic_micromorphic_indices,1], label="Isotropic Micromorphic",
             linewidth=af.LineWidth, marker="d", markersize=af.MarkerSize, color="rebeccapurple")
    plt.plot(strains, Fung_micromorphic_data[Fung_micromorphic_indices,1], label="Micromorphic Fung",
             linewidth=af.LineWidth, marker="s", markersize=af.MarkerSize, color="navy")

    if affine_exists:
        plt.plot(strains, Fung_affine_data[Fung_affine_indices,1], label="Affine Fung",
                 linewidth=af.LineWidth, marker="o", markersize=af.MarkerSize, color="mediumpurple")

    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"Green-Lagrange Strain $E_{11}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.ylabel("Solve Time (s)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "SolveTime.png", dpi=300)
    plt.close(fig1)
