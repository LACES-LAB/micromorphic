import sympy as sp
from sympy import MutableDenseNDimArray as Arr, tensorproduct, tensorcontraction, KroneckerDelta as dl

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
    
def iso4(c1, c2, c3):
    """c1 δ_kl δ_mn + c2 δ_km δ_ln + c3 δ_kn δ_lm"""
    return Arr([c1*dl(k,l)*dl(m,n) + c2*dl(k,m)*dl(l,n) + c3*dl(k,n)*dl(l,m)
            for k in range(d) for l in range(d) for m in range(d) for n in range(d)],
            (d, d, d, d))

def split(expr, *syms):
    """Partial-fraction expr w.r.t. each symbol in turn, then factor each term."""
    for s in syms:
        expr = sp.Add(*[sp.apart(t, s) for t in sp.Add.make_args(expr)])
    return sp.Add(*[sp.factor(t) for t in sp.Add.make_args(expr)])

problem = 3

if problem == 1:

    print("\nSingle Inclusion Contraction phi BC\n")

    r, u, x, y = sp.symbols("r u x y")

    Gradu = sp.MutableDenseMatrix.zeros(2,2)
    Gradu[0,0] = u * ((1/r) - (x**2 / r**3))
    Gradu[0,1] = u * (-x*y/r**3)
    Gradu[1,0] = u * (-x*y/r**3)
    Gradu[1,1] = u * ((1/r) - (y**2 / r**3))
    Gradu = sp.Matrix(Gradu)

    GetPhiBC(Gradu)

elif problem == 2:

    print("\nCylinder torsion/bending phi BC\n")

    theta, psi = sp.symbols("theta psi")

    Gradu_bottom = sp.Matrix([[sp.cos(theta)-1, sp.sin(theta), 0],
                            [-sp.sin(theta), sp.cos(psi)+sp.cos(theta)-2, 0],
                            [0, -sp.sin(psi), 0]])
    GetPhiBC(Gradu_bottom)

    Gradu_top = sp.Matrix([[sp.cos(theta)-1, -sp.sin(theta), 0],
                        [sp.sin(theta), sp.cos(psi)+sp.cos(theta)-2, 0],
                        [0, sp.sin(psi), 0]])
    GetPhiBC(Gradu_top)

elif problem == 3:

    d = 2
    lam, mu, tau, sigma, eta, kappa, nu = sp.symbols('lambda mu tau sigma eta kappa nu')

    A = iso4(lam, mu, mu)
    D = iso4(tau, sigma, sigma)
    B = iso4(eta, kappa, nu)

    mat = lambda T: T.reshape(d*d, d*d).tomatrix()
    ten = lambda M: Arr(M).reshape(d, d, d, d)

    Binv = mat(B).inv()

    # Check inverse 4th order tensor definition
    assert sp.simplify(tensorcontraction(tensorproduct(B, ten(Binv)), (2, 4), (3, 5))) == iso4(0, 1, 0)

    K = ten((mat(A) - mat(D) * Binv * mat(D).T).applyfunc(sp.factor))

    Binv4 = ten(Binv)
    DB  = tensorcontraction(tensorproduct(D, Binv4), (2, 4), (3, 5))
    DBD = tensorcontraction(tensorproduct(DB, D), (2, 6), (3, 7))
    K_check = (A - DBD).applyfunc(sp.factor)

    lam_eff, mu_eff = K[0,0,1,1], K[0,1,0,1]

    # Check whether the 4th order isotropic effective stiffness is the same as that compute for K
    assert sp.simplify(iso4(lam_eff, mu_eff, mu_eff) - K) == Arr.zeros(d, d, d, d)

    lam_split = split(lam_eff, eta, lam)
    mu_split  = split(mu_eff, kappa)

    sp.pprint(lam_split)
    sp.pprint(mu_split)

    #L, M = sp.symbols(r'\lambda_{\mathrm{eff}} \mu_{\mathrm{eff}}')
    #print(sp.latex(sp.Eq(L, lam_split)))
    #print(sp.latex(sp.Eq(M, mu_split)))

else:
    raise Exception(f"Encountered unknown problem: {problem}")
