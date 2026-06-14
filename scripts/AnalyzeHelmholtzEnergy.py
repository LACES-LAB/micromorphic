import AuxFuncs as af
import matplotlib.pyplot as plt
from MicromorphicFungFDUniaxialExtension import ResultDirectory, strains
from numpy import argsort # Used because processes do not always return in correct order

isotropic_micromorphic_data = af.GetCSVFile(ResultDirectory + "isotropic_free_energy.csv")
isotropic_micromorphic_indices = argsort(isotropic_micromorphic_data[:,0]) 

Fung_micromorphic_data = af.GetCSVFile(ResultDirectory + "Fung_free_energy.csv")
Fung_micromorphic_indices = argsort(Fung_micromorphic_data[:,0])

Fung_affine_filename = "../../affine/results/free_energy.csv"
affine_exists = af.CheckExistence(Fung_affine_filename)

if affine_exists:
    Fung_affine_data = af.GetCSVFile(Fung_affine_filename)
    Fung_affine_indices = argsort(Fung_affine_data[:,0])

fig1 = plt.figure(figsize=[8,4])
if fig1:
    plt.plot(strains, isotropic_micromorphic_data[isotropic_micromorphic_indices,1], label="Isotropic Micromorphic",
             linewidth=af.LineWidth, marker="d", markersize=af.MarkerSize, color="rebeccapurple")
    plt.plot(strains, Fung_micromorphic_data[Fung_micromorphic_indices,1], label="Micromorphic Fung",
             linewidth=af.LineWidth+1, marker="s", markersize=af.MarkerSize+1, color="navy")

    if affine_exists:
        plt.plot(strains, Fung_affine_data[Fung_affine_indices,1], label="Affine Fung",
                 linewidth=af.LineWidth-1, marker="o", markersize=af.MarkerSize-1, color="mediumpurple")

    plt.legend(fontsize=af.FontSize)
    plt.xlabel(r"Green-Lagrange Strain $E_{11}$", fontsize=af.FontSize)
    plt.xticks(fontsize=af.FontSize)
    plt.xscale("log")
    plt.ylabel("Helmholtz Free Energy (kJ)", fontsize=af.FontSize)
    plt.yticks(fontsize=af.FontSize)
    plt.yscale("log")
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDirectory + "HelmholtzEnergy.png", dpi=300)
    plt.close(fig1)
