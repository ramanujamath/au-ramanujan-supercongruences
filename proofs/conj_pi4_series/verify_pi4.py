"""Checks for the proof of Conjecture 9.7:
  sum_{t>=1} (-1)^t (566t^2-445t+89) C(3t,t) / (t^4 (2t-1)(3t-1) C(2t,t)^3) = -2 pi^4/5.
Exact (SymPy): P14(t-1/2,1/2), dg/dk at k=1/2 equals -T(t)/6 (t>=2 and t=1), Phi(1/2,k)=2/(k+1/2)^3,
the k->oo limit c_t. Numerical (mpmath): s(k) = 2 zeta(3) - 2 zeta(3,k+1/2), the series value.
Run from this folder:  python3 verify_pi4.py
"""
import sympy as sp, mpmath as mp, os
here=os.path.dirname(os.path.abspath(__file__))
P=sp.sympify(open(os.path.join(here,'../../journal/anc/cert_XIV.txt')).read())
n_,k_=sp.symbols('n k'); t=sp.symbols('t',integer=True,positive=True); h=sp.Rational(1,2)
def Phi(n,k):  # F14 without the sign (-1)^n
    return sp.gamma(n+h)**10/sp.gamma(2*n)**5*(2*k+n+h)*sp.gamma(k+h)**5*sp.gamma(k+3*n)/(sp.gamma(k+n+1)**5*sp.gamma(k-2*n+sp.Rational(3,2)))
T=(-1)**t*(566*t**2-445*t+89)*sp.binomial(3*t,t)/(t**4*(2*t-1)*(3*t-1)*sp.binomial(2*t,t)**3)
# 1. boundary column
k=sp.symbols("k",positive=True); ok1=sp.simplify(sp.gammasimp(Phi(h,k)*(k+h)**3/2))==1; print("Phi(1/2,k)=2/(k+1/2)^3:",ok1)
# 2. P14 on the line k=1/2
Pv=sp.factor(P.subs({n_:t-h,k_:h})); print('P14(t-1/2,1/2) =',Pv)
# 3. derivative identity, t>=2: 1/Gamma(3-2t+e) = -(2t-3)! e + O(e^2)
n=t-h
rest=(-1)**t*sp.gamma(n+h)**10/sp.gamma(2*n)**5*(1+n+h)*sp.gamma(1)**5*sp.gamma(h+3*n)/sp.gamma(h+n+1)**5*Pv/(n**5*(h+n+1)**5*(2+2*n+1))
r=sp.simplify(sp.gammasimp(sp.combsimp((rest*(-sp.factorial(2*t-3))/T).rewrite(sp.gamma))))
print('t>=2: dg/dk(t,1/2) / T(t) =',r)
g1=-Phi(h,k)*P.subs({n_:h,k_:k})/(h**5*(k+h+1)**5*(4*k+2*h+1))
print('t=1:  dg/dk(1,1/2) / T(1) =',sp.nsimplify(sp.simplify(sp.diff(sp.gammasimp(g1),k).subs(k,h))/T.subs(t,1)))
# 4. limit k->oo: leading k-coefficient of P14
lc=sp.Poly(sp.expand(P),k_).LC(); print('leading k^9 coefficient of P14:',sp.factor(lc))
# numerics
mp.mp.dps=50
Pn=sp.lambdify((n_,k_),P,'mpmath')
def g(tt,kk):
    nn=tt-mp.mpf(1)/2
    ph=mp.gamma(nn+0.5)**10*mp.rgamma(2*nn)**5*(2*kk+nn+0.5)*mp.gamma(kk+0.5)**5*mp.gamma(kk+3*nn)*mp.rgamma(kk+nn+1)**5*mp.rgamma(kk-2*nn+1.5)
    return (-1)**tt*ph*Pn(nn,kk)/(nn**5*(kk+nn+1)**5*(4*kk+2*nn+1))
for kk in [mp.mpf('0.7'),mp.mpf('2.3'),mp.mpf(10)]:
    s=mp.nsum(lambda tt:g(int(tt),kk),[1,80]); print('k=',kk,' s(k)-(2z3-2z(3,k+1/2)) =',mp.nstr(s-2*mp.zeta(3)+2*mp.zeta(3,kk+0.5),5))
Tn=lambda tt:(-1)**tt*(566*tt*tt-445*tt+89)*mp.binomial(3*tt,tt)/(tt**4*(2*tt-1)*(3*tt-1)*mp.binomial(2*tt,tt)**3)
print('series + 2pi^4/5 =',mp.nstr(mp.nsum(lambda tt:Tn(int(tt)),[1,mp.inf])+2*mp.pi**4/5,5))
