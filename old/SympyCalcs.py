import sympy as sp

# This is to compute the analytical expression for zero-valued couple strain on boundary
r, u, x, y = sp.symbols("r u x y")
dim = 2

print("\nSingle Inclusion Contraction phi BC\n")

Gradu = sp.MutableDenseMatrix.zeros(dim,dim)
Gradu[0,0] = u * ((1/r) - (x**2 / r**3))
Gradu[0,1] = u * (-x*y/r**3)
Gradu[1,0] = u * (-x*y/r**3)
Gradu[1,1] = u * ((1/r) - (y**2 / r**3))
Gradu = sp.Matrix(Gradu)

tmp1 = sp.MutableDenseMatrix.zeros(dim,dim)
for i in range(0,dim):
    for j in range(0,dim):
        if i==j:
            tmp1[i,j] = Gradu[j,i] + 1
        else:
            tmp1[i,j] = Gradu[j,i]
tmp1 = sp.Matrix(tmp1)
tmp1_inv = tmp1.inv()

bc = sp.MutableDenseMatrix.zeros(dim,dim)
for i in range(0,dim):
    for j in range(0,dim):
        for k in range(0,dim):
            bc[i,j] -= tmp1_inv[i,k]*Gradu[j,k]
        print(sp.simplify(sp.factor(bc[i,j])))


print("\nUniaxial extension phi BC\n")

u_x, nu = sp.symbols("u_x, nu")

Gradu = sp.Matrix([[u_x, 0],[0, -nu*u_x]])
phi_bc = - (Gradu.T + sp.Identity(dim)).inv() * Gradu.T

for i in range(0,dim):
    for j in range(0,dim):
        print(phi_bc[i,j])
print()
