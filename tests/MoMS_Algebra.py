import sympy as sp

def DivSimpPrintMatTrans(mat, coords):
    tmp_lcl_1 = sp.MutableDenseNDimArray.zeros(dim)
    for i in range(0,dim):
        tmp_lcl_1[i] = 0
        for j in range(0,dim):
            tmp_lcl_1[i] += sp.diff(sp.expand(mat[j,i]),coords[j])
        print(sp.simplify(sp.factor(tmp_lcl_1[i])))
    return None

def DivSimpPrint3rdOrderTens(tens, coords):
    tmp_lcl_1 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for i in range(0,dim):
        for j in range(0,dim):
            tmp_lcl_1[i,j] = 0
            for k in range(0,dim):
                tmp_lcl_1[i,j] += sp.diff(sp.expand(tens[i,j,k]),coords[k])
            print(sp.simplify(sp.factor(tmp_lcl_1[i,j])))
    return None

def TransformSComponent(Scomp, F):
    tmp_lcl_1 = sp.MutableDenseNDimArray.zeros(dim,dim)
    tmp_lcl_2 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for i in range(0,dim):
        for m in range(0,dim):
            tmp_lcl_1[i,m] = 0
            for k in range(0,dim):
                tmp_lcl_1[i,m] += F[i,k]*Scomp[k,m]
    for i in range(0,dim):
        for j in range(0,dim):
            tmp_lcl_2[i,j] = 0
            for m in range(0,dim):
                tmp_lcl_2[i,j] += tmp_lcl_1[i,m]*F[j,m]
    return tmp_lcl_2

def TransformMComponent(Mcomp, F, chi):
    tmp_lcl_1 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    tmp_lcl_2 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for i in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                tmp_lcl_1[i,n,p] = 0
                for m in range(0,dim):
                    tmp_lcl_1[i,n,p] += F[i,m]*Mcomp[m,n,p]
    for i in range(0,dim):
        for j in range(0,dim):
            for p in range(0,dim):
                tmp_lcl_2[i,j,p] = 0
                for n in range(0,dim):
                    tmp_lcl_2[i,j,p] += F[j,n]*tmp_lcl_1[i,n,p]
    for i in range(0,dim):
        for j in range(0,dim):
            for k in range(0,dim):
                tmp_lcl_1[i,j,k] = 0
                for p in range(0,dim):
                    tmp_lcl_1[i,j,k] += tmp_lcl_2[i,j,p]*chi[k,p]
    return tmp_lcl_1

def SimpPrintMatTrans(mat):
    for i in range(0,dim):
        for j in range(0,dim):
            print(sp.simplify(sp.factor(mat[j,i])))
    return None

BLM = True
BAM = True
dim = 2 # Method of manufactured solutions in 2-D
x, y = sp.symbols("x y")
coords = [x,y]

Lambda, mu, eta, nu, kappa, tau, sigma = sp.symbols("lambda mu eta nu kappa tau sigma")
tau1, tau2, tau3, tau4, tau5, tau6 = sp.symbols("tau_1 tau_2 tau_3 tau_4 tau_5, tau_6")
tau7, tau8, tau9, tau10, tau11 = sp.symbols("tau_7 tau_8 tau_9 tau_10 tau_11")

Gradu = sp.MutableDenseNDimArray.zeros(dim,dim)
Gradu[0,0] = 3*x**2
Gradu[0,1] = 0
Gradu[1,0] = 0
Gradu[1,1] = 3*y**2

F = sp.MutableDenseNDimArray.zeros(dim,dim)
F[0,0] = Gradu[0,0] + 1
F[0,1] = 0
F[1,0] = 0
F[1,1] = Gradu[1,1] + 1

phi = sp.MutableDenseNDimArray.zeros(dim,dim)
phi[0,0] = x**2
phi[0,1] = x**2 + y**2
phi[1,0] = y**2 + x**2
phi[1,1] = y**2

chi = sp.MutableDenseNDimArray.zeros(dim,dim)
chi[0,0] = phi[0,0] + 1
chi[0,1] = phi[0,1]
chi[1,0] = phi[1,0] 
chi[1,1] = phi[1,1] + 1

Gradphi = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
Gradphi[0,0,0] = 2*x
Gradphi[0,1,0] = 2*x
Gradphi[1,0,0] = 2*x
Gradphi[1,1,0] = 0
Gradphi[0,0,1] = 0
Gradphi[0,1,1] = 2*y
Gradphi[1,0,1] = 2*y
Gradphi[1,1,1] = 2*y

if BLM:

    print("\nBalance of Linear Momentum Residual Terms\n")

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
    trans_temp1 = TransformSComponent(term1, F)
    DivSimpPrintMatTrans(trans_temp1, coords)

    # mu + sigma term
    term2 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for k in range(0,dim):
        for m in range(0,dim):
            term2[k,m] = (mu+sigma)*(Gradu[k,m]+Gradu[m,k])
            for p in range(0,dim):
                term2[k,m] += (mu+sigma)*Gradu[p,k]*Gradu[p,m]
    trans_temp2 = TransformSComponent(term2, F)
    DivSimpPrintMatTrans(trans_temp2, coords)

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
    trans_temp3 = TransformSComponent(term3, F)
    DivSimpPrintMatTrans(trans_temp3, coords)

    # kappa term
    term4 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for k in range(0,dim):
        for m in range(0,dim):
            term4[k,m] = kappa*(phi[k,m]+Gradu[m,k])
            for p in range(0,dim):
                term4[k,m] += kappa*Gradu[p,k]*phi[p,m]
    trans_temp4 = TransformSComponent(term4, F)
    DivSimpPrintMatTrans(trans_temp4, coords)

    # nu term
    term5 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for k in range(0,dim):
        for m in range(0,dim):
            term5[k,m] = nu*(phi[m,k]+Gradu[k,m])
            for p in range(0,dim):
                term5[k,m] += nu*Gradu[p,m]*phi[p,k]
    trans_temp5 = TransformSComponent(term5, F)
    DivSimpPrintMatTrans(trans_temp5, coords)

if BAM:

    print("\nBalance of Angular Momentum Residual Terms\n")

    # tau1 term
    term1 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term1_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    term1_sub2 = sp.MutableDenseNDimArray.zeros(dim)
    for m in range(0,dim):
        term1_sub1[m] = 0
        for q in range(0,dim):
            term1_sub1[m] += tau1*Gradphi[q,m,q]
            for r in range(0,dim):
                term1_sub1[m] += tau1*Gradu[r,q]*Gradphi[r,m,q]
    for n in range(0,dim):
        term1_sub2[n] = 0
        for q in range(0,dim):
            term1_sub2[n] += tau1*Gradphi[n,q,q]
            for r in range(0,dim):
                term1_sub2[n] += tau1*Gradu[r,n]*Gradphi[r,q,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (n==p):
                    term1[m,n,p] += term1_sub1[m]
                if (m==p):
                    term1[m,n,p] += term1_sub2[n]
    term1_trans = TransformMComponent(term1, F, chi)
    DivSimpPrint3rdOrderTens(term1_trans, coords)

    # tau2 term
    term2 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term2_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    term2_sub2 = sp.MutableDenseNDimArray.zeros(dim)
    for m in range(0,dim):
        term2_sub1[m] = 0
        for q in range(0,dim):
            term2_sub1[m] += tau2*Gradphi[q,q,m]
            for r in range(0,dim):
                term2_sub1[m] += tau2*Gradu[r,q]*Gradphi[r,q,m]
    for p in range(0,dim):
        term2_sub2[p] = 0
        for q in range(0,dim):
            term2_sub2[p] += tau2*Gradphi[p,q,q]
            for r in range(0,dim):
                term2_sub2[p] += tau2*Gradu[r,p]*Gradphi[r,q,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (n==p):
                    term2[m,n,p] += term2_sub1[m]
                if (m==n):
                    term2[m,n,p] += term2_sub2[p]
    term2_trans = TransformMComponent(term2, F, chi)
    DivSimpPrint3rdOrderTens(term2_trans, coords)

    # tau3 term
    term3 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term3_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    for m in range(0,dim):
        term3_sub1[m] = 0
        for q in range(0,dim):
            term3_sub1[m] += tau3*Gradphi[m,q,q]
            for r in range(0,dim):
                term3_sub1[m] += tau3*Gradu[r,m]*Gradphi[r,q,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (n==p):
                    term3[m,n,p] += term3_sub1[m]
    term3_trans = TransformMComponent(term3, F, chi)
    DivSimpPrint3rdOrderTens(term3_trans, coords)

    # tau4 term
    term4 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term4_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    for n in range(0,dim):
        term4_sub1[n] = 0
        for q in range(0,dim):
            term4_sub1[n] += tau4*Gradphi[q,n,q]
            for r in range(0,dim):
                term4_sub1[n] += tau4*Gradu[r,q]*Gradphi[r,n,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (m==p):
                    term4[m,n,p] += term4_sub1[n]
    term4_trans = TransformMComponent(term4, F, chi)
    DivSimpPrint3rdOrderTens(term4_trans, coords)

    # tau5 term
    term5 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term5_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    term5_sub2 = sp.MutableDenseNDimArray.zeros(dim)
    for n in range(0,dim):
        term5_sub1[n] = 0
        for q in range(0,dim):
            term5_sub1[n] += tau5*Gradphi[q,q,n]
            for r in range(0,dim):
                term5_sub1[n] += tau5*Gradu[r,q]*Gradphi[r,q,n]
    for p in range(0,dim):
        term5_sub2[p] = 0
        for q in range(0,dim):
            term5_sub2[p] += tau5*Gradphi[q,p,q]
            for r in range(0,dim):
                term5_sub2[p] += tau5*Gradu[r,q]*Gradphi[r,p,q]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (m==p):
                    term5[m,n,p] += term5_sub1[n]
                if (m==n):
                    term5[m,n,p] += term5_sub2[p]
    term5_trans = TransformMComponent(term5, F, chi)
    DivSimpPrint3rdOrderTens(term5_trans, coords)

    # tau6 term
    term6 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    term6_sub1 = sp.MutableDenseNDimArray.zeros(dim)
    for p in range(0,dim):
        term6_sub1[p] = 0
        for q in range(0,dim):
            term6_sub1[p] += tau6*Gradphi[q,q,p]
            for r in range(0,dim):
                term6_sub1[p] += tau6*Gradu[r,q]*Gradphi[r,q,p]
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                if (m==n):
                    term6[m,n,p] += term6_sub1[p]
    term6_trans = TransformMComponent(term6, F, chi)
    DivSimpPrint3rdOrderTens(term6_trans, coords)

    # tau7 term
    term7 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term7[m,n,p] += tau7*Gradphi[m,n,p]
                for r in range(0,dim):    
                    term7[m,n,p] += tau7*Gradu[r,m]*Gradphi[r,n,p]
    term7_trans = TransformMComponent(term7, F, chi)
    DivSimpPrint3rdOrderTens(term7_trans, coords)

    # tau8 term
    term8 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term8[m,n,p] += tau8*Gradphi[n,p,m]
                term8[m,n,p] += tau8*Gradphi[p,m,n]
                for r in range(0,dim):
                    term8[m,n,p] += tau8*Gradu[r,n]*Gradphi[r,p,m]
                    term8[m,n,p] += tau8*Gradu[r,p]*Gradphi[r,m,n]
    term8_trans = TransformMComponent(term8, F, chi)
    DivSimpPrint3rdOrderTens(term8_trans, coords)

    # tau9 term
    term9 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term9[m,n,p] += tau9*Gradphi[p,n,m]
                for r in range(0,dim):
                    term9[m,n,p] += tau9*Gradu[r,p]*Gradphi[r,n,m]
    term9_trans = TransformMComponent(term9, F, chi)
    DivSimpPrint3rdOrderTens(term9_trans, coords)

    # tau10 term
    term10 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term10[m,n,p] += tau10*Gradphi[m,p,n]
                for r in range(0,dim):
                    term10[m,n,p] += tau10*Gradu[r,m]*Gradphi[r,p,n]
    term10_trans = TransformMComponent(term10, F, chi)
    DivSimpPrint3rdOrderTens(term10_trans, coords)


    # tau11 term
    term11 = sp.MutableDenseNDimArray.zeros(dim,dim,dim)
    for m in range(0,dim):
        for n in range(0,dim):
            for p in range(0,dim):
                term11[m,n,p] += tau11*Gradphi[n,m,p]
                for r in range(0,dim):
                    term11[m,n,p] += tau11*Gradu[r,n]*Gradphi[r,m,p]
    term11_trans = TransformMComponent(term11, F, chi)
    DivSimpPrint3rdOrderTens(term11_trans, coords)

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
    term12_trans = TransformSComponent(term12, F)
    SimpPrintMatTrans(term12_trans)

    # sigma term
    term13 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for q in range(0,dim):
        for m in range(0,dim):
            term13[q,m] += sigma*(Gradu[q,m]+Gradu[m,q])
            for p in range(0,dim):
                term13[q,m] += sigma*Gradu[p,q]*Gradu[p,m]
    term13_trans = TransformSComponent(term13, F)
    SimpPrintMatTrans(term13_trans)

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
    term14_trans = TransformSComponent(term14, F)
    SimpPrintMatTrans(term14_trans)

    # (kappa-sigma) term
    term15 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for q in range(0,dim):
        for m in range(0,dim):
            term15[q,m] += (kappa-sigma)*(phi[q,m]+Gradu[m,q])
            for p in range(0,dim):
                term15[q,m] += (kappa-sigma)*Gradu[p,q]*phi[p,m]  
    term15_trans = TransformSComponent(term15, F)
    SimpPrintMatTrans(term15_trans)

    # (nu-sigma) term
    term16 = sp.MutableDenseNDimArray.zeros(dim,dim)
    for q in range(0,dim):
        for m in range(0,dim):
            term16[q,m] += (nu-sigma)*(phi[m,q]+Gradu[q,m])
            for p in range(0,dim):
                term16[q,m] += (nu-sigma)*Gradu[p,m]*phi[p,q]
    term16_trans = TransformSComponent(term16, F)
    SimpPrintMatTrans(term16_trans)
