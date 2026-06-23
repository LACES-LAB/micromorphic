import numpy as np
from scipy.optimize import least_squares

data1 = np.loadtxt("../results/BiaxialExtension/SunSacksData1.csv", delimiter=",")
data2 = np.loadtxt("../results/BiaxialExtension/SunSacksData2.csv", delimiter=",")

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

    E11_data = data1[:,0]
    S11_data = data1[:,1]

    E22_data = data2[:,0]
    S22_data = data2[:,1]

    E12_data = np.linspace(0., -0.065, 76)
    S12_data = -np.logspace(1., 3.637, num=76, base=np.e) # based on simulation
    
    pred = FungModel([E11_data, E22_data, E12_data], p)

    scale11 = np.max(np.abs(S11_data))
    scale22 = np.max(np.abs(S22_data))
    scale12 = np.max(np.abs(S12_data))

    r1 = (pred[0] - S11_data)/scale11
    r2 = (pred[1] - S22_data)/scale22
    r3 = (pred[2] - S12_data)/scale12

    return np.concatenate([r1, r2, r3])

p0 = np.array([5., 50., 50., 0., 50., 0., 0.,])

result = least_squares(Residuals, p0, method="trf",
                       bounds=([3., 0., 0., -50., 0., -50, -50], 
                               [7., 100., 100., 50., 100., 50., 50.]),
                        ftol=1e-12, xtol=1e-12, gtol=1e-12)

print(f"a = {result.x[0]:.2f}")
print(f"A1 = {result.x[1]:.2f}")
print(f"A2 = {result.x[2]:.2f}")
print(f"A3 = {result.x[3]:.2f}")
print(f"A4 = {result.x[4]:.2f}")
print(f"A5 = {result.x[5]:.2f}")
print(f"A6 = {result.x[6]:.2f}")
