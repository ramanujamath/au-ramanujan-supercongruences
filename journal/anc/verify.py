import sympy as sp, sys, pickle
from fractions import Fraction as Fr
from math import comb
from ct2 import *
B,X1,X2=sp.symbols('B X1 X2')
H3n=sp.Symbol('H3n')
def val_at(e, kv_off, nv_off):
    """evaluate weight expression w(n',k') at n'=n+nv_off, k'=n+kv_off (kv_off>=1) in terms of n-level symbols"""
    j,i=nv_off,kv_off
    sub={Hk: Hn+sum(1/(n+l) for l in range(1,i+1)),
         H2k: H2n+sum(1/(n+l)**2 for l in range(1,i+1)),
         Hnk: X1+sum(1/(2*n+l) for l in range(1,i+j+1)),
         H2nk: X2+sum(1/(2*n+l)**2 for l in range(1,i+j+1)),
         H2k_: X1+sum(1/(2*n+l) for l in range(1,2*i+1))}
    return e.subs(sub,simultaneous=True).subs({k:n+i},simultaneous=True).subs({n:n},simultaneous=True) if False else e.subs(sub,simultaneous=True).subs(k,n+i).subs(n,n)  # n shift handled by caller
def Kval(j,i):  # K(n+j,n+i)/B * S^{-1}
    num=sp.prod([2*n+l for l in range(1,i+j+1)]); den=sp.prod([n+l for l in range(1,i+1)])*sp.prod([n+l for l in range(1,j+1)])
    return (-1)**i*sp.binomial(j,j-i)*0+(-1)**i*sp.ff(n+j,j-i)/sp.factorial(j-i)*num/den
def closed_shift(C,j):
    e=C
    sub={Hn:Hn+sum(1/(n+l) for l in range(1,j+1)),
         H2n:H2n+sum(1/(n+l)**2 for l in range(1,j+1)),
         H3n:H3n+sum(1/(n+l)**3 for l in range(1,j+1)),
         hn2:hn2+S*sum((-1)**l/(n+l)**2 for l in range(1,j+1)),
         hn3:hn3+S*sum((-1)**l/(n+l)**3 for l in range(1,j+1)),
         Nn:Nn+S*sum((-1)**l*(Hn+sum(1/(n+r) for r in range(1,l+1)))/(n+l)**2 for l in range(1,j+1)),
         S:S*(-1)**j}
    return e.subs(sub,simultaneous=True)
def red_S(e):
    e=sp.expand(e); return sp.expand(e.subs(S**2,1)).subs(S**3,S)
def verify(w, C, J, cj, g):
    # (i) telescoping identity
    lhs=sum(cj[j]*rho(j)*shift_nj(w,j) for j in range(J+1))
    rhs=Kk*shift_k(g)-g
    ok1 = sp.simplify(sp.together(lhs-rhs))==0
    # (ii) boundary
    g1=g.subs({Hk:1,H2k:1,Hnk:Hn+1/(n+1),H2nk:H2n+1/(n+1)**2,H2k_:sp.Rational(3,2)},simultaneous=True).subs(k,1)
    G1=-n*(n+1)*g1
    sk=Kk*shift_k(g)
    sk=sk.subs({Hk:Hn,H2k:H2n,Hnk:X1,H2nk:X2,H2k_:X1},simultaneous=True)
    Gtop=S*B*sp.limit(sp.together(sk),k,n) if False else S*B*sp.cancel(sp.together(sk)).subs(k,n)
    tb=0
    for j in range(1,J+1):
        for i in range(1,j+1):
            wv=w
            # w(n+j, n+i): first shift n->n+j in the explicit n's (none in w except via Hnk handled), then k
            wv=val_at(w,i,j)
            wv=wv.subs(n,n) 
            tb+=cj[j]*S*B*Kval(j,i)*wv
    RHS=Gtop-G1+tb
    LHS=sum(cj[j]*closed_shift(C,j) for j in range(J+1))
    ok2 = red_S(sp.together(LHS-RHS).as_numer_denom()[0])==0
    return ok1, ok2
