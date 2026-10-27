import paths
import analysis.aux as aa
import numpy as np
from scipy.optimize import least_squares
import matplotlib.pyplot as plt

DATA_DIR = "../results/BiaxialExtension/zero_phi/"
A4_MIN = 65.
FRAC = 0.1

def asinh_res(pred, obs, frac=FRAC):
    """ Used to normalize the residual and improve weighting of points. """
    s = frac * np.max(np.abs(obs))
    return np.arcsinh(pred / s) - np.arcsinh(obs / s)

def GetRSquaredError(S_vals, S_true):
    """ Get the R^2 Error between the data and modeled stress values. """
    ss_residuals = np.sum((S_true - S_vals) ** 2)
    ss_total = np.sum((S_true - np.mean(S_true)) ** 2)
    R2 = 1 - (ss_residuals / ss_total)
    return R2

def sort_curve(d):
    """ Order points outward from the origin using strain and stress together. """
    e = np.abs(d[:,0]) / np.max(np.abs(d[:,0]))
    s = np.abs(d[:,1]) / np.max(np.abs(d[:,1]))
    return d[np.argsort(e + s)]

def FungStiffness(p):
    """ Compute the undeformed Fung material matrix in Voigt notation. """
    a, A1, A2, A3, A4, A5, A6 = p[:7]
    return a * np.array([[A1, A3, A5], [A3, A2, A6], [A5, A6, A4]])

def MicromorphicFungStiffness(p):
    """ Compute the undeformed Fung micromorphic material matrix in Voigt notation. """
    eta, nu, kappa, tau, sigma = p[7], p[8], p[9], p[10], p[11]
    K1 = (2.*sigma**2)/(kappa+nu)
    K2 = (2.*(sigma+tau)**2)/(2.*eta+kappa+nu)
    M = np.array([[-K2, K1-K2, 0.], [K1-K2, -K2, 0.], [0., 0., -K1]])
    return FungStiffness(p) + M

def CheckPositiveDefinite(stiffness_mat):
    """ Check the positive definiteness of a Voigt material matrix. """
    eig_min = np.linalg.eigvalsh(stiffness_mat)[0]
    assert eig_min > 0.
    print("Material tensor is positive definite in the reference configuration.")

def FungModel(X, p):
    """ Fung model for least squares fitting. """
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

def FungResiduals(p):
    """ Fung residuals for least-squares fitting. """
    E11_data, S11_data = data1[:,0], data1[:,1]
    E22_data, S22_data = data2[:,0], data2[:,1]
    E12_data, S12_data = data3[:,0], data3[:,1]
    
    pred = FungModel([E11_data, E22_data, E12_data], p)

    r1 = asinh_res(pred[0], S11_data)
    r2 = asinh_res(pred[1], S22_data)
    r3 = asinh_res(pred[2], S12_data)

    return np.concatenate([r1, r2, r3])

def FungMicromorphicModel(X, p):
    """ Fung micromorphic model for least squares fitting. """
    E11, E22, E12 = X[0], X[1], X[2]
    a, A1, A2, A3, A4, A5, A6 = p[0], p[1], p[2], p[3], p[4], p[5], p[6]
    eta, nu, kappa, tau, sigma = p[7], p[8], p[9], p[10], p[11]

    Lambda = A1*E11**2 
    Lambda += A2*E22**2 
    Lambda += 2.*A3*E11*E22
    Lambda += A4*E12**2
    Lambda += 2.*A5*E11*E12
    Lambda += 2.*A6*E12*E22

    K1 = (2.*sigma**2)/(kappa+nu)
    K2 = (2.*(sigma+tau)**2)/(2.*eta+kappa+nu)

    S11 = a*(A1*E11 + A3*E22 + A5*E12)*np.exp(Lambda) 
    S11 += -K1*E11 + (K1 - K2)*(E11+E22)
    
    S22 = a*(A2*E22 + A3*E11 + A6*E12)*np.exp(Lambda)
    S22 += -K1*E22 + (K1 - K2)*(E11+E22)

    S12 = a*(A4*E12 + A5*E11 + A6*E22)*np.exp(Lambda)
    S12 -= K1*E12
    
    return np.array([S11, S22, S12])

def FungMicromorphicResiduals(p):
    """ Fung micromorphic residuals for least squares fitting."""
    E11_data, S11_data = data1[:,0], data1[:,1]
    E22_data, S22_data = data2[:,0], data2[:,1]
    E12_data, S12_data = data3[:,0], data3[:,1]
    
    pred = FungMicromorphicModel([E11_data, E22_data, E12_data], p)

    r1 = asinh_res(pred[0], S11_data)
    r2 = asinh_res(pred[1], S22_data)
    r3 = asinh_res(pred[2], S12_data)

    return np.concatenate([r1, r2, r3])

data1 = sort_curve(np.loadtxt(DATA_DIR + "S11.csv", delimiter=","))
data2 = sort_curve(np.loadtxt(DATA_DIR + "S22.csv", delimiter=","))
data3 = sort_curve(np.loadtxt(DATA_DIR + "S12.csv", delimiter=","))
S_true = np.vstack([data1[:,1], data2[:,1], data3[:,1]])

lb = [0., 0., 0., -100., A4_MIN, -100, -100]
ub = [10., 200., 200., 100., 200., 100., 100.]
p0 = [(lb[i]+ub[i])/2. for i in range(0,len(ub))]
result = least_squares(FungResiduals, p0, method="trf", loss="linear", jac="3-point",
                        bounds=(lb, ub), ftol=1e-10, xtol=1e-10, gtol=1e-10)

print("\nFung only material parameters:")
print(f"a_a = {result.x[0]:.2f}")
print(f"A1_a = {result.x[1]:.2f}")
print(f"A2_a = {result.x[2]:.2f}")
print(f"A3_a = {result.x[3]:.2f}")
print(f"A4_a = {result.x[4]:.2f}")
print(f"A5_a = {result.x[5]:.2f}")
print(f"A6_a = {result.x[6]:.2f}")

CheckPositiveDefinite(FungStiffness(result.x))

E_vals = [data1[:,0], data2[:,0], data3[:,0]]
f_S_vals = FungModel(E_vals, result.x)
f_R2 = GetRSquaredError(f_S_vals, S_true)
print(f"Aggregate R^2: {f_R2:.4f}")

aa.CreateDirectory(aa.PlotDir)

fig1 = plt.figure(figsize=[8,6])
if fig1:
    plt.scatter(data1[:,0], data1[:,1], color="dodgerblue", label=r"$S_{11}$ data")
    plt.scatter(data2[:,0], data2[:,1], color="plum", label=r"$S_{22}$ data")
    plt.plot(data1[:,0], f_S_vals[0], color="navy", label=r"$S_{11}$ best-fit", 
             marker="s", markersize=aa.MarkerSize-6, linewidth=aa.LineWidth-1)
    plt.plot(data2[:,0], f_S_vals[1], color="rebeccapurple", label=r"$S_{22}$ best-fit", 
             marker="^", markersize=aa.MarkerSize-6, linewidth=aa.LineWidth-1)
    plt.legend(fontsize=14)
    plt.xlabel("Green-Lagrange Strain", fontsize=14)
    plt.xticks(fontsize=14)
    plt.ylabel("PK2 Stress", fontsize=14)
    plt.yticks(fontsize=14)
    plt.ylim([-50., 1000.])
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "FungFitComparison.png", dpi=300)
    plt.close(fig1)

fig2 = plt.figure(figsize=[8,6])
if fig2:
    plt.scatter(data3[:,0], data3[:,1], color="turquoise", label=r"$S_{12}$ data")
    plt.plot(data3[:,0], f_S_vals[2], color="teal", label=r"$S_{12}$ best-fit",
                marker="o", markersize=aa.MarkerSize-6, linewidth=aa.LineWidth-1)
    plt.legend(fontsize=14)
    plt.xlabel("Green-Lagrange Shear Strain", fontsize=14)
    plt.xticks(fontsize=14)
    plt.gca().invert_xaxis() 
    plt.ylabel("PK2 Shear Stress", fontsize=14)
    plt.yticks(fontsize=14)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "FungShearComparison", dpi=300)
    plt.close(fig2)

lb = [0., 0., 0., -100., A4_MIN, -100., -100, 0., 0., 0., 0., 0.]
ub = [10., 200., 200., 100., 200., 100., 100., 100., 100., 100., 100., 100.]
p0 = [(lb[i]+ub[i])/2. for i in range(0,len(ub))]
result = least_squares(FungMicromorphicResiduals, p0, method="trf", loss="linear", jac="3-point",
                            bounds=(lb, ub), ftol=1e-12, xtol=1e-12, gtol=1e-12)

# Done to augment stiffness slightly because unique best-fit nu and kappa are not attainable
result.x[8] *= 0.9
result.x[9] *= 1.1

print("\nFung micromorphic material parameters:")
print(f"a_m = {result.x[0]:.2f}")
print(f"A1_m = {result.x[1]:.2f}")
print(f"A2_m = {result.x[2]:.2f}")
print(f"A3_m = {result.x[3]:.2f}")
print(f"A4_m = {result.x[4]:.2f}")
print(f"A5_m = {result.x[5]:.2f}")
print(f"A6_m = {result.x[6]:.2f}")
print(f"eta = {result.x[7]:.2f}")
print(f"nu = {result.x[8]:.2f}")
print(f"kappa = {result.x[9]:.2f}")
print(f"tau = {result.x[10]:.2f}")
print(f"sigma = {result.x[11]:.2f}")

CheckPositiveDefinite(MicromorphicFungStiffness(result.x))

m_S_vals = FungMicromorphicModel(E_vals, result.x)
m_R2 = GetRSquaredError(m_S_vals, S_true)
print(f"Aggregate R^2: {m_R2:.4f}\n")

fig3 = plt.figure(figsize=[8,6])
if fig3:
    plt.scatter(data1[:,0], data1[:,1], color="darkorange", label=r"$S_{11}$ data")
    plt.scatter(data2[:,0], data2[:,1], color="limegreen", label=r"$S_{22}$ data")
    plt.plot(data1[:,0], m_S_vals[0], color="saddlebrown", label=r"$S_{11}$ best-fit", 
             marker="s", markersize=aa.MarkerSize-6, linewidth=aa.LineWidth-1)
    plt.plot(data2[:,0], m_S_vals[1], color="darkgreen", label=r"$S_{22}$ best-fit", 
             marker="^", markersize=aa.MarkerSize-6, linewidth=aa.LineWidth-1)
    plt.legend(fontsize=14)
    plt.xlabel("Green-Lagrange Strain", fontsize=14)
    plt.xticks(fontsize=14)
    plt.ylabel("PK2 Stress", fontsize=14)
    plt.yticks(fontsize=14)
    plt.ylim([-50., 1000.])
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "FungMicromorphicFitComparison.png", dpi=300)
    plt.close(fig3)

fig4 = plt.figure(figsize=[8,6])
if fig4:
    plt.scatter(data3[:,0], data3[:,1], color="gray", label=r"$S_{12}$ data")
    plt.plot(data3[:,0], m_S_vals[2], color="black", label=r"$S_{12}$ best-fit",
                marker="o", markersize=aa.MarkerSize-6, linewidth=aa.LineWidth-1)
    plt.legend(fontsize=14)
    plt.xlabel("Green-Lagrange Shear Strain", fontsize=14)
    plt.xticks(fontsize=14)
    plt.gca().invert_xaxis() 
    plt.ylabel("PK2 Shear Stress", fontsize=14)
    plt.yticks(fontsize=14)
    plt.tight_layout(pad=0.8)
    plt.savefig(aa.PlotDir + "FungMicromorphicShearComparison", dpi=300)
    plt.close(fig4)
