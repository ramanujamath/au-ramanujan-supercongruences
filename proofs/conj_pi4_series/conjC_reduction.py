"""Finite (truncated) form of the k-derivative identity behind Conjecture 9.7, and Conjecture C.
For p prime, m=(p-1)/2, n=t-1/2, k=1/2+i, with f,g the XIV pair on the half-integer lattice:
  sum_{t=1}^m T(t) = -6 [ s_m'(1/2+J) - A_J + 6 H_J^{(4)} ],
  s_m'(k) = sum_{t=1}^m d/dk g(t,k),  A_J = sum_{i=0}^{J-1} d/dk f(m+1,1/2+i).
Checks (exact rationals): the identity for J=m, valuations of each piece, and
  sum_{t<=m} T(t) == -36 H_m^{(4)} == -(2232/5) p B_{p-5}  (mod p^2).
Run: python3 conjC_reduction.py
"""
from fractions import Fraction as Fr
import sympy as sp, math, os
here=os.path.dirname(os.path.abspath(__file__))
n_,k_=sp.symbols('n k')
P=sp.Poly(sp.sympify(open(os.path.join(here,'../../journal/anc/cert_XIV.txt')).read()),n_,k_)
Pt=[(a,b,Fr(int(c.p),int(c.q))) for (a,b),c in zip(P.monoms(),P.coeffs())]
Pv=lambda n,k: sum(c*n**a*k**b for a,b,c in Pt)
Pk=lambda n,k: sum(c*b*n**a*k**(b-1) for a,b,c in Pt if b)
H=lambda a: sum(Fr(1,j) for j in range(1,a)); fa=math.factorial
def gam(t,i):
    a1,a2,a3,a4,a5,a6=t,2*t-1,i+1,i+3*t-1,i+t+1,i+3-2*t
    base=Fr(fa(a1-1)**10,fa(a2-1)**5)*Fr(fa(a3-1)**5*fa(a4-1),fa(a5-1)**5)
    if a6>=1: v=base/fa(a6-1); return v, v*(5*H(a3)+H(a4)-5*H(a5)-H(a6))
    M=-a6; return Fr(0), base*(-1)**M*fa(M)
def fd(t,i):
    n=Fr(2*t-1,2); k=Fr(1,2)+i; v,d=gam(t,i); L=2*k+n+Fr(1,2); return (-1)**t*(d*L+2*v)
def gd(t,i):
    n=Fr(2*t-1,2); k=Fr(1,2)+i; v,d=gam(t,i)
    num=(2*k+n+Fr(1,2))*Pv(n,k); den=n**5*(k+n+1)**5*(4*k+2*n+1)
    dnum=2*Pv(n,k)+(2*k+n+Fr(1,2))*Pk(n,k); dden=n**5*(5*(k+n+1)**4*(4*k+2*n+1)+4*(k+n+1)**5)
    return (-1)**t*(d*num/den+v*(dnum*den-num*dden)/den**2)
T=lambda t: Fr((-1)**t*(566*t*t-445*t+89)*math.comb(3*t,t),t**4*(2*t-1)*(3*t-1)*math.comb(2*t,t)**3)
def vp(x,p):
    if x==0: return 99
    a,b,v=x.numerator,x.denominator,0
    while a%p==0: a//=p; v+=1
    while b%p==0: b//=p; v-=1
    return v
for p in [7,11,13,17,19,23,29,31,41,43]:
    m=(p-1)//2; sT=sum(T(t) for t in range(1,m+1))
    s=sum(gd(t,m) for t in range(1,m+1)); A=sum(fd(m+1,i) for i in range(m)); H4=sum(Fr(1,j**4) for j in range(1,m+1))
    B=sp.bernoulli(p-5); B=Fr(int(B.p),int(B.q))
    print(p,'identity',sT==-6*(s-A+6*H4),' min v(df terms)',min(vp(fd(m+1,i),p) for i in range(m)),
          ' v(s)',vp(s,p),' v(A)',vp(A,p),' v(sumT)',vp(sT,p),
          ' v(sumT+36H4)',vp(sT+36*H4,p),' v(sumT+2232/5 pB)',vp(sT+Fr(2232,5)*p*B,p))
