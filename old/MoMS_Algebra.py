import sympy as sp

# 0 = Mindlin's linear micromorphic elasticity
# 1 = Eringen's linear micromorphic elasticity
# 2 = Eringen's finite deformation micromorphic elasticity
# 3 = Fung Eringen's finite deformation micromorphic elasticity
# 4 = Physical isotropic finite deformation micromorphic elasticity
# 5 = Physical Fung finite deformation micromorphic elasticity
formulation = 5

# Space dimension (2-D or 3-D)
dim = 2

if dim == 2:

    x, y = sp.symbols("x y")
    coords = [x, y]

    u = sp.MutableDenseNDimArray.zeros(dim)
    u[0] = x**3
    u[1] = y**3

    phi = sp.MutableDenseNDimArray.zeros(dim,dim)
    phi[0,0] = x**2
    phi[0,1] = x**2 + y**2
    phi[1,0] = x**2 + y**2
    phi[1,1] = y**2

elif dim == 3:

    x, y, z = sp.symbols("x y z")
    coords = [x, y, z]

    u = sp.MutableDenseNDimArray.zeros(dim)
    u[0] = x**3
    u[1] = y**3
    u[2] = z**3

    phi = sp.MutableDenseNDimArray.zeros(dim,dim)
    phi[0,0] = x**2
    phi[0,1] = x**2 + y**2
    phi[0,2] = x**2 + z**2
    phi[1,0] = x**2 + y**2
    phi[1,1] = y**2
    phi[1,2] = y**2 + z**2
    phi[2,0] = x**2 + z**2
    phi[2,1] = y**2 + z**2
    phi[2,2] = z**2

else:
    raise Exception(f"Method of manufactured solutions not implemented for dimension: {dim}")

Gradu = sp.MutableDenseNDimArray.zeros(dim,dim)
Gradphi = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
for i in range(0,dim):
    for j in range(0,dim):
        Gradu[i,j] = sp.diff(u[i], coords[j])
        for k in range(0,dim):
            Gradphi[i,j,k] = sp.diff(phi[i,j], coords[k])

if formulation == 0:

    Lambda, mu, b1, b2, b3, g1, g2 = sp.symbols("lambda mu b_1 b_2 b_3 g_1 g_2")
    A1, A2, A3, A4, A5, A8 = sp.symbols("A_1 A_2 A_3 A_4 A_5 A_8")
    A10, A11, A13, A14, A15 = sp.symbols("A_10 A_11 A_13 A_14 A_15")

    print("\nForce Vector Terms\n")

    f = sp.MutableDenseNDimArray.zeros(dim)
    for i in range(0,dim):
        f[i] = 0
        for j in range(0,dim):
            f[i] -= (mu + b2 + 2*g2)*sp.diff(Gradu[i,j], coords[j])
            f[i] -= (mu + b3 + 2*g2)*sp.diff(Gradu[j,i], coords[j])
            f[i] -= (Lambda + b1 + 2*g1)*sp.diff(Gradu[j,j], coords[i]) # j = p
            f[i] += (b2 + g2)*sp.diff(phi[i,j], coords[j])
            f[i] += (b3 + g2)*sp.diff(phi[j,i], coords[j])
            f[i] += (b1 + g1)*sp.diff(phi[j,j], coords[i]) # j = p
        f[i] = sp.collect(sp.simplify(sp.factor(f[i])), [Lambda, mu, b1, b2, b3, g1, g2])
        print(f[i], "\n")

    print("Moment Tensor Terms\n")

    psi = sp.MutableDenseNDimArray.zeros(dim,dim)
    for i in range(0,dim):
        for j in range(0,dim):
            psi[i,j] -= b2*(Gradu[i,j] - phi[i,j])
            psi[i,j] -= b3*(Gradu[j,i] - phi[j,i])
            psi[i,j] -= g2*(Gradu[i,j] + Gradu[j,i])

            for p in range(0,dim):
                psi[i,j] -= A1*sp.diff(Gradphi[p,p,i], coords[j])
                psi[i,j] -= A2*sp.diff(Gradphi[p,p,j], coords[i])
                psi[i,j] -= A4*sp.diff(Gradphi[i,p,p], coords[j])
                psi[i,j] -= A5*sp.diff(Gradphi[p,i,p], coords[j])
                psi[i,j] -= A5*sp.diff(Gradphi[j,p,p], coords[i])
                psi[i,j] -= A8*sp.diff(Gradphi[p,j,p], coords[i])
                psi[i,j] -= A10*sp.diff(Gradphi[i,j,p], coords[p])
                psi[i,j] -= A11*sp.diff(Gradphi[j,p,i], coords[p])
                psi[i,j] -= A11*sp.diff(Gradphi[p,i,j], coords[p])
                psi[i,j] -= A13*sp.diff(Gradphi[i,p,j], coords[p])
                psi[i,j] -= A14*sp.diff(Gradphi[j,i,p], coords[p])
                psi[i,j] -= A15*sp.diff(Gradphi[p,j,i], coords[p])

                if i == j:
                    psi[i,j] -= b1*(Gradu[p,p] - phi[p,p])
                    psi[i,j] -= g1*Gradu[p,p]

                for k in range(0,dim):
                    if i == j:
                        psi[i,j] -= A1*sp.diff(Gradphi[k,p,p], coords[k])
                        psi[i,j] -= A2*sp.diff(Gradphi[p,k,p], coords[k])
                        psi[i,j] -= A3*sp.diff(Gradphi[p,p,k], coords[k])
            
            psi[i,j] = sp.collect(sp.simplify(sp.factor(psi[i,j])), [b1, b2, b3, g1, g2, 
                                        A1, A2, A3, A4, A5, A8, A10, A11, A13, A14, A15])
            print(psi[i,j], "\n")

elif formulation == 1:

    Lambda, mu, eta, nu, kappa, tau, sigma = sp.symbols("lambda mu eta nu kappa tau sigma")
    tau1, tau2, tau3, tau4, tau5, tau6 = sp.symbols("tau_1 tau_2 tau_3 tau_4 tau_5, tau_6")
    tau7, tau8, tau9, tau10, tau11 = sp.symbols("tau_7 tau_8 tau_9 tau_10 tau_11")

    print("\nForce Vector Terms\n")

    f = sp.MutableDenseNDimArray.zeros(dim)
    for i in range(0,dim):
        f[i] = 0
        for j in range(0,dim):
            f[i] -= (Lambda + tau + eta)*sp.diff(Gradu[j,j], coords[i]) # j = p
            f[i] -= (mu + sigma + nu)*sp.diff(Gradu[j,i], coords[j])
            f[i] -= (mu + sigma + kappa)*sp.diff(Gradu[i,j], coords[j])
            f[i] -= eta*sp.diff(phi[j,j], coords[i]) # j = p
            f[i] -= kappa*sp.diff(phi[j,i], coords[j])
            f[i] -= nu*sp.diff(phi[i,j], coords[j])
        f[i] = sp.collect(sp.simplify(sp.factor(f[i])), [Lambda, mu, eta, nu, kappa, tau, sigma])
        print(f[i], "\n")

    print("Moment Tensor Terms\n")

    psi = sp.MutableDenseNDimArray.zeros(dim,dim)
    for i in range(0,dim):
        for j in range(0,dim):
            psi[i,j] += kappa*Gradu[j,i]
            psi[i,j] += nu*Gradu[i,j]
            psi[i,j] += (nu - sigma)*phi[j,i]
            psi[i,j] += (kappa - sigma)*phi[i,j]

            for p in range(0,dim):
                psi[i,j] -= tau1*sp.diff(Gradphi[p,p,i], coords[j])
                psi[i,j] -= tau2*sp.diff(Gradphi[p,p,j], coords[i])
                psi[i,j] -= tau4*sp.diff(Gradphi[i,p,p], coords[j])
                psi[i,j] -= tau5*sp.diff(Gradphi[p,i,p], coords[j])
                psi[i,j] -= tau5*sp.diff(Gradphi[j,p,p], coords[i])
                psi[i,j] -= tau6*sp.diff(Gradphi[p,j,p], coords[i])
                psi[i,j] -= tau7*sp.diff(Gradphi[i,j,p], coords[p])
                psi[i,j] -= tau8*sp.diff(Gradphi[j,p,i], coords[p])
                psi[i,j] -= tau8*sp.diff(Gradphi[p,i,j], coords[p])
                psi[i,j] -= tau9*sp.diff(Gradphi[i,p,j], coords[p])
                psi[i,j] -= tau10*sp.diff(Gradphi[j,i,p], coords[p])
                psi[i,j] -= tau11*sp.diff(Gradphi[p,j,i], coords[p])

                if i == j:
                    psi[i,j] += eta*Gradu[p,p]
                    psi[i,j] += (eta - tau)*phi[p,p]

                for k in range(0,dim):
                    if i == j:
                        psi[i,j] -= tau1*sp.diff(Gradphi[k,p,p], coords[k])
                        psi[i,j] -= tau2*sp.diff(Gradphi[p,k,p], coords[k])
                        psi[i,j] -= tau3*sp.diff(Gradphi[p,p,k], coords[k])
            
            psi[i,j] = sp.collect(sp.simplify(sp.factor(psi[i,j])), [eta, nu, kappa, tau, sigma,
                                        tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8, tau9, tau10, tau11])
            print(psi[i,j], "\n")

elif formulation >= 2 and formulation <= 5:

    if (dim != 2):
        raise Exception("Finite deformation method of manufactured solutions only implemented for dim=2")
        
    def TransDivSimpPrintSTComponent(S_comp, coords, dim, F):
        tmp_lcl_1 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for i in range(0,dim):
            for j in range(0,dim):
                tmp_lcl_1[i,j] = 0
                for m in range(0,dim):
                    tmp_lcl_1[i,j] += S_comp[i,m]*F[j,m]
        tmp_lcl_2 = sp.MutableDenseNDimArray.zeros(dim)
        for i in range(0,dim):
            tmp_lcl_2[i] = 0
            for j in range(0,dim):
                tmp_lcl_2[i] += sp.diff(sp.expand(tmp_lcl_1[j,i]),coords[j])
            print(sp.simplify(sp.factor(tmp_lcl_2[i])), "\n")

    def TransSimpPrintSSTComponent(SS_comp, dim, F):
        tmp_lcl_1 = sp.MutableDenseNDimArray.zeros(dim,dim)
        tmp_lcl_2 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for i in range(0,dim):
            for m in range(0,dim):
                tmp_lcl_1[i,m] = 0
                for k in range(0,dim):
                    tmp_lcl_1[i,m] += F[i,k]*SS_comp[k,m]
        for i in range(0,dim):
            for j in range(0,dim):
                tmp_lcl_2[i,j] = 0
                for m in range(0,dim):
                    tmp_lcl_2[i,j] += tmp_lcl_1[i,m]*F[j,m]
        # Extra loops due to printing transpose
        for i in range(0,dim):
            for j in range(0,dim):
                print(sp.simplify(sp.factor(tmp_lcl_2[j,i])), "\n")
        
    def TransDivSimpPrintMComponent(M_comp, coords, dim, F, chi):
        tmp_lcl_1 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
        tmp_lcl_2 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
        for k in range(0,dim):
            for i in range(0,dim):
                for p in range(0,dim):
                    tmp_lcl_1[k,i,p] = 0
                    for n in range(0,dim):
                        tmp_lcl_1[k,i,p] += F[i,n]*M_comp[k,n,p]
        for k in range(0,dim):
            for i in range(0,dim):
                for j in range(0,dim):
                    tmp_lcl_2[k,i,j] = 0
                    for p in range(0,dim):
                        tmp_lcl_2[k,i,j] += tmp_lcl_1[k,i,p]*chi[j,p]
        tmp_lcl_3 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for i in range(0,dim):
            for j in range(0,dim):
                tmp_lcl_3[i,j] = 0
                for k in range(0,dim):
                        tmp_lcl_3[i,j] += sp.diff(sp.expand(tmp_lcl_2[k,i,j]), coords[k])
                print(sp.simplify(sp.factor(tmp_lcl_3[i,j])), "\n")
   
    Lambda, mu, eta, nu, kappa, tau, sigma = sp.symbols("lambda mu eta nu kappa tau sigma")
    tau1, tau2, tau3, tau4, tau5, tau6 = sp.symbols("tau_1 tau_2 tau_3 tau_4 tau_5, tau_6")
    tau7, tau8, tau9, tau10, tau11 = sp.symbols("tau_7 tau_8 tau_9 tau_10 tau_11")

    F = sp.Matrix(Gradu)
    chi = sp.Matrix(phi)
    for i in range(0,dim):
        F[i,i] += 1
        chi[i,i] += 1
    
    print("\nBalance of Linear Momentum Residual Terms\n")

    if formulation == 2 or formulation == 4:
    
        # lambda + tau term
        term1 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term1[k,m] = 0
                if (k==m):
                    for p in range(0,dim):
                        term1[k,m] += (Lambda+tau)*Gradu[p,p]
                        for r in range(0,dim):
                            term1[k,m] += (Lambda+tau)*Gradu[r,p]*Gradu[r,p]/2
        TransDivSimpPrintSTComponent(term1, coords, dim, F)

        # mu + sigma term
        term2 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term2[k,m] = (mu+sigma)*(Gradu[k,m]+Gradu[m,k])
                for p in range(0,dim):
                    term2[k,m] += (mu+sigma)*Gradu[p,k]*Gradu[p,m]
        TransDivSimpPrintSTComponent(term2, coords, dim, F)

    elif formulation == 3 or formulation == 5:

        a, A1, A2, A3, A4, A5, A6 = sp.symbols("a A1 A2 A3 A4 A5 A6")
        
        E = sp.Rational(1,2)*(F.T @ F - sp.Identity(2))

        fung_exponent = sp.simplify(A1*(E[0,0])**2 + A2*(E[1,1])**2 + 2*A3*E[0,0]*E[1,1]
                                    + A4*(E[0,1])**2 + 2*A5*E[0,1]*E[0,0] + 2*A6*E[0,1]*E[1,1])

        fung_stress = sp.MutableDenseMatrix.zeros(dim)
        fung_stress[0,0] = (a/2)*(2*A1*E[0,0] + 2*A3*E[1,1] + 2*A5*E[0,1])*sp.exp(fung_exponent)
        fung_stress[0,1] = (a/2)*(2*A4*E[0,1] + 2*A5*E[0,0] + 2*A6*E[1,1])*sp.exp(fung_exponent)
        fung_stress[1,0] = fung_stress[0,1]
        fung_stress[1,1] = (a/2)*(2*A2*E[1,1] + 2*A3*E[0,0] + 2*A6*E[0,1])*sp.exp(fung_exponent)

        TransDivSimpPrintSTComponent(fung_stress, coords, dim, F)

        # tau term
        term1 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term1[k,m] = 0
                if (k==m):
                    for p in range(0,dim):
                        term1[k,m] += tau*Gradu[p,p]
                        for r in range(0,dim):
                            term1[k,m] += tau*Gradu[r,p]*Gradu[r,p]/2
        TransDivSimpPrintSTComponent(term1, coords, dim, F)

        # sigma term
        term2 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term2[k,m] = sigma*(Gradu[k,m]+Gradu[m,k])
                for p in range(0,dim):
                    term2[k,m] += sigma*Gradu[p,k]*Gradu[p,m]
        TransDivSimpPrintSTComponent(term2, coords, dim, F)

    if formulation == 2 or formulation == 3:

        # Other micromorphic terms apply to both formulations 2 and 3

        # eta term
        term3 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term3[k,m] = 0
                if (k==m):
                    for p in range(0,dim):
                        term3[k,m] += eta*(phi[p,p]+Gradu[p,p])
                        for r in range(0,dim):
                            term3[k,m] += eta*Gradu[r,p]*phi[r,p]
        TransDivSimpPrintSTComponent(term3, coords, dim, F)

        # kappa term
        term4 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term4[k,m] = kappa*(phi[k,m]+Gradu[m,k])
                for p in range(0,dim):
                    term4[k,m] += kappa*Gradu[p,k]*phi[p,m]
        TransDivSimpPrintSTComponent(term4, coords, dim, F)

        # nu term
        term5 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term5[k,m] = nu*(phi[m,k]+Gradu[k,m])
                for p in range(0,dim):
                    term5[k,m] += nu*Gradu[p,m]*phi[p,k]
        TransDivSimpPrintSTComponent(term5, coords, dim, F)

    elif formulation == 4 or formulation == 5:

        E = sp.Rational(1,2)*(F.T @ F - sp.Identity(2))
        Eps = F.T @ (F - chi)

        # eta term
        term3 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term3[k,m] = 0
                if (k==m):
                    for p in range(0,dim):
                        term3[k,m] += eta*Eps[p,p]
        TransDivSimpPrintSTComponent(term3, coords, dim, F)

        # kappa term
        term4 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term4[k,m] = kappa*Eps[k,m]
        TransDivSimpPrintSTComponent(term4, coords, dim, F)

        # nu term
        term5 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for k in range(0,dim):
            for m in range(0,dim):
                term5[k,m] = nu*Eps[m,k]
        TransDivSimpPrintSTComponent(term5, coords, dim, F)

    print("Balance of Angular Momentum Residual Terms\n")

    # tau1 term
    term1 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term1_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    term1_sub2 = sp.MutableDenseNDimArray.zeros(dim)
    for m in range(0,dim):
        term1_sub1[m] = 0
        for q in range(0,dim):
            term1_sub1[m] += tau1*Gradphi[m,q,q]
            for r in range(0,dim):
                term1_sub1[m] += tau1*Gradu[r,m]*Gradphi[r,q,q]
    for n in range(0,dim):
        term1_sub2[n] = 0
        for q in range(0,dim):
            term1_sub2[n] += tau1*Gradphi[q,q,n]
            for r in range(0,dim):
                term1_sub2[n] += tau1*Gradu[r,q]*Gradphi[r,q,n]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (n==p):
                    term1[m,n,p] += term1_sub1[m]
                if (m==p):
                    term1[m,n,p] += term1_sub2[n]
    TransDivSimpPrintMComponent(term1, coords, dim, F, chi)

    # tau2 term
    term2 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term2_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    term2_sub2 = sp.MutableDenseNDimArray.zeros(dim)
    for m in range(0,dim):
        term2_sub1[m] = 0
        for q in range(0,dim):
            term2_sub1[m] += tau2*Gradphi[q,m,q]
            for r in range(0,dim):
                term2_sub1[m] += tau2*Gradu[r,q]*Gradphi[r,m,q]
    for p in range(0,dim):
        term2_sub2[p] = 0
        for q in range(0,dim):
            term2_sub2[p] += tau2*Gradphi[q,q,p]
            for r in range(0,dim):
                term2_sub2[p] += tau2*Gradu[r,q]*Gradphi[r,q,p]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (n==p):
                    term2[m,n,p] += term2_sub1[m]
                if (m==n):
                    term2[m,n,p] += term2_sub2[p]
    TransDivSimpPrintMComponent(term2, coords, dim, F, chi)

    # tau3 term
    term3 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term3_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    for m in range(0,dim):
        term3_sub1[m] = 0
        for q in range(0,dim):
            term3_sub1[m] += tau3*Gradphi[q,q,m]
            for r in range(0,dim):
                term3_sub1[m] += tau3*Gradu[r,q]*Gradphi[r,q,m]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (n==p):
                    term3[m,n,p] += term3_sub1[m]
    TransDivSimpPrintMComponent(term3, coords, dim, F, chi)

    # tau4 term
    term4 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term4_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    for n in range(0,dim):
        term4_sub1[n] = 0
        for q in range(0,dim):
            term4_sub1[n] += tau4*Gradphi[n,q,q]
            for r in range(0,dim):
                term4_sub1[n] += tau4*Gradu[r,n]*Gradphi[r,q,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (m==p):
                    term4[m,n,p] += term4_sub1[n]
    TransDivSimpPrintMComponent(term4, coords, dim, F, chi)

    # tau5 term
    term5 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term5_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    term5_sub2 = sp.MutableDenseNDimArray.zeros(dim)
    for n in range(0,dim):
        term5_sub1[n] = 0
        for q in range(0,dim):
            term5_sub1[n] += tau5*Gradphi[q,n,q]
            for r in range(0,dim):
                term5_sub1[n] += tau5*Gradu[r,q]*Gradphi[r,n,q]
    for p in range(0,dim):
        term5_sub2[p] = 0
        for q in range(0,dim):
            term5_sub2[p] += tau5*Gradphi[p,q,q]
            for r in range(0,dim):
                term5_sub2[p] += tau5*Gradu[r,p]*Gradphi[r,q,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (m==p):
                    term5[m,n,p] += term5_sub1[n]
                if (m==n):
                    term5[m,n,p] += term5_sub2[p]
    TransDivSimpPrintMComponent(term5, coords, dim, F, chi)

    # tau6 term
    term6 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term6_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    for p in range(0,dim):
        term6_sub1[p] = 0
        for q in range(0,dim):
            term6_sub1[p] += tau6*Gradphi[q,p,q]
            for r in range(0,dim):
                term6_sub1[p] += tau6*Gradu[r,q]*Gradphi[r,p,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (m==n):
                    term6[m,n,p] += term6_sub1[p]
    TransDivSimpPrintMComponent(term6, coords, dim, F, chi)

    # tau7 term
    term7 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term7[m,n,p] += tau7*Gradphi[n,p,m]
                for r in range(0,dim):    
                    term7[m,n,p] += tau7*Gradu[r,n]*Gradphi[r,p,m]
    TransDivSimpPrintMComponent(term7, coords, dim, F, chi)

    # tau8 term
    term8 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term8[m,n,p] += tau8*Gradphi[p,m,n]
                term8[m,n,p] += tau8*Gradphi[m,n,p]
                for r in range(0,dim):
                    term8[m,n,p] += tau8*Gradu[r,p]*Gradphi[r,m,n]
                    term8[m,n,p] += tau8*Gradu[r,m]*Gradphi[r,n,p]
    TransDivSimpPrintMComponent(term8, coords, dim, F, chi)

    # tau9 term
    term9 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term9[m,n,p] += tau9*Gradphi[n,m,p]
                for r in range(0,dim):
                    term9[m,n,p] += tau9*Gradu[r,n]*Gradphi[r,m,p]
    TransDivSimpPrintMComponent(term9, coords, dim, F, chi)

    # tau10 term
    term10 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term10[m,n,p] += tau10*Gradphi[p,n,m]
                for r in range(0,dim):
                    term10[m,n,p] += tau10*Gradu[r,p]*Gradphi[r,n,m]
    TransDivSimpPrintMComponent(term10, coords, dim, F, chi)

    # tau11 term
    term11 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term11[m,n,p] += tau11*Gradphi[m,p,n]
                for r in range(0,dim):
                    term11[m,n,p] += tau11*Gradu[r,m]*Gradphi[r,p,n]
    TransDivSimpPrintMComponent(term11, coords, dim, F, chi)

    if formulation == 2 or formulation == 3:
    
        # tau term
        term12 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term12[q,m] = 0
                if (q==m):
                    for p in range(0,dim):
                        term12[q,m] += tau*Gradu[p,p]
                        for r in range(0,dim):
                            term12[q,m] += tau*Gradu[r,p]*Gradu[r,p]/2
        TransSimpPrintSSTComponent(term12, dim, F)

        # sigma term
        term13 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term13[q,m] += sigma*(Gradu[q,m]+Gradu[m,q])
                for p in range(0,dim):
                    term13[q,m] += sigma*Gradu[p,q]*Gradu[p,m]
        TransSimpPrintSSTComponent(term13, dim, F)

        # (eta-tau) term
        term14 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term14[q,m] = 0
                if (q==m):
                    for p in range(0,dim):
                        term14[q,m] += (eta-tau)*(phi[p,p]+Gradu[p,p])
                        for r in range(0,dim):
                            term14[q,m] += (eta-tau)*Gradu[r,p]*phi[r,p]
        TransSimpPrintSSTComponent(term14, dim, F)

        # (nu-sigma) term
        term15 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term15[q,m] += (nu-sigma)*(phi[q,m]+Gradu[m,q])
                for p in range(0,dim):
                    term15[q,m] += (nu-sigma)*Gradu[p,q]*phi[p,m]  
        TransSimpPrintSSTComponent(term15, dim, F)

        # (kappa-sigma) term
        term16 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term16[q,m] += (kappa-sigma)*(phi[m,q]+Gradu[q,m])
                for p in range(0,dim):
                    term16[q,m] += (kappa-sigma)*Gradu[p,m]*phi[p,q]
        TransSimpPrintSSTComponent(term16, dim, F)

    elif formulation == 4 or formulation == 5:

        # tau term
        term12 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                if (q==m):
                    for p in range(0,dim):
                        term12[q,m] += tau*E[p,p]
        TransSimpPrintSSTComponent(term12, dim, F)

        # sigma term
        term13 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term13[q,m] = 2*sigma*E[q,m]
        TransSimpPrintSSTComponent(term13, dim, F)

        # (eta-tau) term (reversed from formulation document)
        term14 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                if (q==m):
                    for p in range(0,dim):
                        term14[q,m] += (eta-tau)*Eps[p,p]
        TransSimpPrintSSTComponent(term14, dim, F)

        # (kappa-sigma) term (reversed from formulation document)
        term15 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term15[q,m] = (kappa-sigma)*Eps[q,m]
        TransSimpPrintSSTComponent(term15, dim, F)

        # (nu-sigma) term (reversed from formulation document)
        term16 = sp.MutableDenseNDimArray.zeros(dim,dim)
        for q in range(0,dim):
            for m in range(0,dim):
                term16[q,m] = (nu-sigma)*Eps[m,q]
        TransSimpPrintSSTComponent(term16, dim, F)

else:
    raise Exception(f"Method of manufactured solutions not implemented for fomulation: {formulation}")
