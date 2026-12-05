from padic import *
from special_terms import term
import sympy as sp
def Zvals(eps):
    """Z_j(c) as polynomials: Z2 mod p^2, Z1, Z3 mod p."""
    hv=hval(eps); cc=c4
    z={}
    z[1,0]=hv[('N',1)]/4; z[1,2]=hv[('M',1)]/2-z[1,0]
    z[2,0]=hv[('N',2)]/16; z[2,2]=hv[('M',2)]/4-z[2,0]
    z[3,0]=hv[('N',3)]/64; z[3,2]=hv[('M',3)]/8-z[3,0]
    # reflection n -> p-n : class c -> eps-c
    z[1,eps%4]=-z[1,0]; z[1,(eps-2)%4]=-z[1,2]
    z[3,eps%4]=-z[3,0]; z[3,(eps-2)%4]=-z[3,2]
    z[2,eps%4]=z[2,0]+2*P*z[3,0]; z[2,(eps-2)%4]=z[2,2]+2*P*z[3,2]
    out={}
    for (j,c),v in z.items(): out[j,c]=trunc(v,{1:1,2:2,3:1}[j])
    return out
Qt={-2:sp.Rational(1,16),-1:sp.Rational(9,16),0:sp.Rational(9,16),1:sp.Rational(225,16)}  # Q by t=u-2
def tclass(e_cls,base,eps):   # e = a - t p with a = base (mod 4): e = base - t*eps
    for t in (-2,-1,0,1):
        if (base-t*eps-e_cls)%4==0: return t
def Lambda0(eps):
    z=Zvals(eps)
    def S(j,c,lo,hi):
        """sum_{lo<=e<=hi, e=c mod 4} e^{-j} as full Z minus boundary terms; boundaries given relative to 1 or p."""
        v=z[j,c]
        for e in range(1,lo):
            if e%4==c: v-=sp.Rational(1,e**j)
        for d in range(1,hi_gap(hi)+1):
            if (eps-d)%4==c: v-=1/(P-d)**j
        return v
    def hi_gap(hi): return hi
    tot=0
    for c in range(4):
        ta=tclass(c,3,eps); tb=tclass(c,1,eps)
        # first: e in [2, p-3]  (gap 2 at top: exclude p-1,p-2)
        A2=Sr(z,2,c,2,2,eps); A3=Sr(z,3,c,2,2,eps); A1=Sr(z,1,c,2,2,eps)
        tot+=Qt[ta]*(sp.Rational(1,8)*(A2-2*ta*P*A3)+P/4*(A2-A1))
        B2=Sr(z,2,c,4,0,eps); B3=Sr(z,3,c,4,0,eps); B1=Sr(z,1,c,4,0,eps)
        tot+=Qt[tb]*(-sp.Rational(1,8)*(B2-2*tb*P*B3)+P/4*(B2+B1))
    return trunc(tot,2)
def Sr(z,j,c,lo,gap,eps):
    v=z[j,c]
    for e in range(1,lo):
        if e%4==c: v-=sp.Rational(1,e**j)
    for d in range(1,gap+1):
        if (eps-d)%4==c: v-=1/(P-d)**j
    return trunc(v,{1:1,2:2,3:1}[j])
def F0():  # 8192 Fhat(p,0) / p^5  mod p^2
    return trunc(-1/((1-2*P)*(3-2*P)**2)*expS(-20*(P*q-P**2*q**2/2),2),2)
