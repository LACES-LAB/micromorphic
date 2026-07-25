import numpy as np
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
import AuxiliaryFunctions as af

data1 = np.loadtxt("../results/BiaxialExtension/S11.csv", delimiter=",")
data2 = np.loadtxt("../results/BiaxialExtension/S22.csv", delimiter=",")
data3 = np.loadtxt("../results/BiaxialExtension/S12.csv", delimiter=",")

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

def Residuals(p):

    E11_data, S11_data = data1[:,0], data1[:,1]
    E22_data, S22_data = data2[:,0], data2[:,1]
    E12_data, S12_data = data3[:,0], data3[:,1]
    
    pred = FungModel([E11_data, E22_data, E12_data], p)

    w11, w22, w12 = 1., 1., 1.

    r1 = w11*(pred[0] - S11_data)
    r2 = w22*(pred[1] - S22_data)
    r3 = w12*(pred[2] - S12_data)

    return np.concatenate([r1, r2, r3])

p0 = np.array([5., 50., 50., 0., 50., 0., 0.,])

result = least_squares(Residuals, p0, method="trf", loss="linear", jac="3-point",
                        bounds=([0., 0., 0., -100., 0., -100, -100], 
                                [10., 200., 200., 100., 200., 100., 100.]),
                        ftol=1e-12, xtol=1e-12, gtol=1e-12)

print(f"a = {result.x[0]:.2f}")
print(f"A1 = {result.x[1]:.2f}")
print(f"A2 = {result.x[2]:.2f}")
print(f"A3 = {result.x[3]:.2f}")
print(f"A4 = {result.x[4]:.2f}")
print(f"A5 = {result.x[5]:.2f}")
print(f"A6 = {result.x[6]:.2f}")

E11_vals = data1[:,0]
E22_vals = data2[:,0]
E12_vals = data3[:,0]

E_vals = [E11_vals, E22_vals, E12_vals]
S_vals = FungModel(E_vals, result.x)

S_true = np.vstack([data1[:,1], data2[:,1], data3[:,1]])
residuals = S_true - S_vals
ss_residuals = np.sum((S_true - S_vals) ** 2)
ss_total= np.sum((S_true - np.mean(S_true)) ** 2)
R2 = 1 - (ss_residuals / ss_total)

print(f"Aggregate R^2: {R2:.2f}")

fig1 = plt.figure(figsize=[8,6])
if fig1:
    plt.scatter(data1[:,0], data1[:,1], color="dodgerblue", label=r"$S_{11}$ data")
    plt.scatter(data2[:,0], data2[:,1], color="plum", label=r"$S_{22}$ data")
    plt.plot(E11_vals, S_vals[0], color="navy", label=r"$S_{11}$ best-fit", 
             marker="s", markersize=af.MarkerSize-6, linewidth=af.LineWidth-1)
    plt.plot(E22_vals, S_vals[1], color="rebeccapurple", label=r"$S_{22}$ best-fit", 
             marker="^", markersize=af.MarkerSize-6, linewidth=af.LineWidth-1)
    plt.legend(fontsize=14)
    plt.xlabel("Green-Lagrange Strain", fontsize=14)
    plt.xticks(fontsize=14)
    plt.ylabel("PK2 Stress", fontsize=14)
    plt.yticks(fontsize=14)
    plt.tight_layout(pad=0.8)
    plt.savefig(str(af.PlotDir + "FitComparison.png"), dpi=300)
    plt.close(fig1)
