import numpy as np
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
import AuxiliaryFunctions as af
from pathlib import Path

data_dir = "../results/BiaxialExtension/zero_phi/"

data1 = np.loadtxt(data_dir + "S11.csv", delimiter=",")
data2 = np.loadtxt(data_dir + "S22.csv", delimiter=",")
data3 = np.loadtxt(data_dir + "S12.csv", delimiter=",")

data1 = data1[data1[:, 0].argsort()]
data2 = data2[data2[:, 0].argsort()]
data3 = data3[data3[:, 0].argsort()[::-1]]
data3[:,1] *= -1.

def FungModel(X, p):
    E11, E22, E12 = X[0], X[1], X[2]
    a, A1, A2, A3, A4, A5, A6 = p[0], p[1], p[2], p[3], p[4], p[5], p[6]

    Lambda = A1*E11**2 
    Lambda += A2*E22**2 
    Lambda += 2.*A3*E11*E22
    Lambda += A4*E12**2
    Lambda += 2.*A5*E11*E12
    Lambda += 2.*A6*E12*E22

    S11 = a*(A1*E11 + A3*E22 + A5*E12)*np.exp(Lambda)
    S22 = a*(A2*E22 + A3*E11 + A6*E12)*np.exp(Lambda)
    S12 = a*(A4*E12 + A5*E11 + A6*E22)*np.exp(Lambda)
    
    return np.array([S11, S22, S12])

def rel(pred, obs, frac=0.1):
    floor = frac * np.max(np.abs(obs))
    return (pred - obs) / np.maximum(np.abs(obs), floor)

def FungResiduals(p):

    E11_data, S11_data = data1[:,0], data1[:,1]
    E22_data, S22_data = data2[:,0], data2[:,1]
    E12_data, S12_data = data3[:,0], data3[:,1]
    
    pred = FungModel([E11_data, E22_data, E12_data], p)

    r1 = rel(pred[0], S11_data)
    r2 = rel(pred[1], S22_data)
    r3 = rel(pred[2], S12_data)

    return np.concatenate([r1, r2, r3])

def GetRSquaredError(S_vals):
    S_true = np.vstack([data1[:,1], data2[:,1], data3[:,1]])
    ss_residuals = np.sum((S_true - S_vals) ** 2)
    ss_total = np.sum((S_true - np.mean(S_true)) ** 2)
    R2 = 1 - (ss_residuals / ss_total)
    return R2

Fung_p0 = np.array([5., 50., 50., 0., 50., 0., 0.,])
Fung_result = least_squares(FungResiduals, Fung_p0, method="trf", loss="linear", jac="3-point",
                        bounds=([0., 0., 0., -100., 0., -100, -100], 
                                [10., 200., 200., 100., 400., 100., 100.]),
                        ftol=1e-12, xtol=1e-12, gtol=1e-12)

print("\nFung only material parameters:")
print(f"a = {Fung_result.x[0]:.2f}")
print(f"A1 = {Fung_result.x[1]:.2f}")
print(f"A2 = {Fung_result.x[2]:.2f}")
print(f"A3 = {Fung_result.x[3]:.2f}")
print(f"A4 = {Fung_result.x[4]:.2f}")
print(f"A5 = {Fung_result.x[5]:.2f}")
print(f"A6 = {Fung_result.x[6]:.2f}")

E11_vals = data1[:,0]
E22_vals = data2[:,0]
E12_vals = data3[:,0]

E_vals = [E11_vals, E22_vals, E12_vals]
Fung_S_vals = FungModel(E_vals, Fung_result.x)
Fung_R2 = GetRSquaredError(Fung_S_vals)
print(f"Aggregate R^2: {Fung_R2:.4f}")

ResultPath = Path(af.PlotDir)
ResultPath.mkdir(parents=True, exist_ok=True)

fig1 = plt.figure(figsize=[8,6])
if fig1:
    plt.scatter(data1[:,0], data1[:,1], color="dodgerblue", label=r"$S_{11}$ data")
    plt.scatter(data2[:,0], data2[:,1], color="plum", label=r"$S_{22}$ data")
    plt.plot(E11_vals, Fung_S_vals[0], color="navy", label=r"$S_{11}$ best-fit", 
             marker="s", markersize=af.MarkerSize-6, linewidth=af.LineWidth-1)
    plt.plot(E22_vals, Fung_S_vals[1], color="rebeccapurple", label=r"$S_{22}$ best-fit", 
             marker="^", markersize=af.MarkerSize-6, linewidth=af.LineWidth-1)
    plt.legend(fontsize=14)
    plt.xlabel("Green-Lagrange Strain", fontsize=14)
    plt.xticks(fontsize=14)
    plt.ylabel("PK2 Stress", fontsize=14)
    plt.yticks(fontsize=14)
    plt.ylim([-50., 1000.])
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "FungFitComparison.png", dpi=300)
    plt.close(fig1)

def FungMicromorphicModel(X, p):
    E11, E22, E12 = X[0], X[1], X[2]
    a, A1, A2, A3, A4, A5, A6 = p[0], p[1], p[2], p[3], p[4], p[5], p[6]
    sigma, tau = p[7], p[8]

    Lambda = A1*E11**2 
    Lambda += A2*E22**2 
    Lambda += 2.*A3*E11*E22
    Lambda += A4*E12**2
    Lambda += 2.*A5*E11*E12
    Lambda += 2.*A6*E12*E22

    S11 = a*(A1*E11 + A3*E22 + A5*E12)*np.exp(Lambda) + 2.*sigma*E11 + tau*(E11+E22)
    S22 = a*(A2*E22 + A3*E11 + A6*E12)*np.exp(Lambda) + 2.*sigma*E22 + tau*(E11+E22)
    S12 = a*(A4*E12 + A5*E11 + A6*E22)*np.exp(Lambda) + 2.*sigma*E12
    
    return np.array([S11, S22, S12])

def FungMicromorphicResiduals(p):

    E11_data, S11_data = data1[:,0], data1[:,1]
    E22_data, S22_data = data2[:,0], data2[:,1]
    E12_data, S12_data = data3[:,0], data3[:,1]
    
    pred = FungMicromorphicModel([E11_data, E22_data, E12_data], p)

    r1 = rel(pred[0], S11_data)
    r2 = rel(pred[1], S22_data)
    r3 = rel(pred[2], S12_data)

    return np.concatenate([r1, r2, r3])

Fung_micromorphic_p0 = np.array([5., 50., 50., 0., 50., 0., 0., 0., 0.])
Fung_micromorphic_result = least_squares(FungMicromorphicResiduals, Fung_micromorphic_p0, method="trf", loss="linear", jac="3-point",
                                    bounds=([0., 0., 0., -100., 0., -100, -100, -100., -100.], 
                                            [10., 200., 200., 100., 300., 100., 100., 100., 150.]),
                                    ftol=1e-12, xtol=1e-12, gtol=1e-12)

print("\nFung micromorphic material parameters:")
print(f"a = {Fung_micromorphic_result.x[0]:.2f}")
print(f"A1 = {Fung_micromorphic_result.x[1]:.2f}")
print(f"A2 = {Fung_micromorphic_result.x[2]:.2f}")
print(f"A3 = {Fung_micromorphic_result.x[3]:.2f}")
print(f"A4 = {Fung_micromorphic_result.x[4]:.2f}")
print(f"A5 = {Fung_micromorphic_result.x[5]:.2f}")
print(f"A6 = {Fung_micromorphic_result.x[6]:.2f}")
print(f"sigma = {Fung_micromorphic_result.x[7]:.2f}")
print(f"tau = {Fung_micromorphic_result.x[8]:.2f}")

Fung_micromorphic_S_vals = FungMicromorphicModel(E_vals, Fung_micromorphic_result.x)
Fung_micromorphic_R2 = GetRSquaredError(Fung_micromorphic_S_vals)
print(f"Aggregate R^2: {Fung_micromorphic_R2:.4f}\n")

fig2 = plt.figure(figsize=[8,6])
if fig2:
    plt.scatter(data1[:,0], data1[:,1], color="darkorange", label=r"$S_{11}$ data")
    plt.scatter(data2[:,0], data2[:,1], color="limegreen", label=r"$S_{22}$ data")
    plt.plot(E11_vals, Fung_micromorphic_S_vals[0], color="saddlebrown", label=r"$S_{11}$ best-fit", 
             marker="s", markersize=af.MarkerSize-6, linewidth=af.LineWidth-1)
    plt.plot(E22_vals, Fung_micromorphic_S_vals[1], color="darkgreen", label=r"$S_{22}$ best-fit", 
             marker="^", markersize=af.MarkerSize-6, linewidth=af.LineWidth-1)
    plt.legend(fontsize=14)
    plt.xlabel("Green-Lagrange Strain", fontsize=14)
    plt.xticks(fontsize=14)
    plt.ylabel("PK2 Stress", fontsize=14)
    plt.yticks(fontsize=14)
    plt.ylim([-50., 1000.])
    plt.tight_layout(pad=0.8)
    plt.savefig(af.PlotDir + "FungMicromorphicFitComparison.png", dpi=300)
    plt.close(fig2)
