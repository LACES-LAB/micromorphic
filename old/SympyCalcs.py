import sympy as sp

def GetPhiBC(Gradu):
    """Get the phi boundary condition that minimizes the 
        Helmholtz free energy for a known displacement gradient."""
    assert Gradu.shape[0] == Gradu.shape[1]
    dim = Gradu.shape[0]
    phi_bc = sp.simplify(-(Gradu.T + sp.Identity(dim)).inv() * Gradu.T)
    for i in range(0,dim):
        for j in range(0,dim):
            print(phi_bc[i,j])
    print()


print("\nSingle Inclusion Contraction phi BC\n")

r, u, x, y = sp.symbols("r u x y")

Gradu = sp.MutableDenseMatrix.zeros(2,2)
Gradu[0,0] = u * ((1/r) - (x**2 / r**3))
Gradu[0,1] = u * (-x*y/r**3)
Gradu[1,0] = u * (-x*y/r**3)
Gradu[1,1] = u * ((1/r) - (y**2 / r**3))
Gradu = sp.Matrix(Gradu)

GetPhiBC(Gradu)

print("\nBiaxial extension phi BC\n")

u_x, u_y, L = sp.symbols("u_x, u_y, L")

Gradu = sp.Matrix([[u_x/L, 0],[0, u_y/L]])

GetPhiBC(Gradu)

print("\nCylinder torsion/bending phi BC\n")

theta, psi = sp.symbols("theta, psi")

Gradu_bottom = sp.Matrix([[sp.cos(theta)-1, sp.sin(theta), 0],
                          [-sp.sin(theta), sp.cos(psi)+sp.cos(theta)-2, 0],
                          [0, -sp.sin(psi), 0]])

GetPhiBC(Gradu_bottom)

Gradu_top = sp.Matrix([[sp.cos(theta)-1, -sp.sin(theta), 0],
                       [sp.sin(theta), sp.cos(psi)+sp.cos(theta)-2, 0],
                       [0, sp.sin(psi), 0]])

GetPhiBC(Gradu_top)
