"""Verify the WZ relations F(n+1,k)-F(n,k) = G(n,k+1)-G(n,k) for the Series XIII and XIV pairs.

F13(n,k) = (-1)^n Gamma(n+1/2)^10/Gamma(2n)^5 * (2k+3n+1/2) Gamma(k+n+1/2)^5 Gamma(k+4n) / (Gamma(k+2n+1)^5 Gamma(k-n+3/2))
F14(n,k) = (-1)^n Gamma(n+1/2)^10/Gamma(2n)^5 * (2k+n+1/2) Gamma(k+1/2)^5 Gamma(k+3n) / (Gamma(k+n+1)^5 Gamma(k-2n+3/2))
G13 = F13*P13/(n^5 (k+2n+1)^5 (4k+6n+1)),  G14 = F14*P14/(n^5 (k+n+1)^5 (4k+2n+1)).
Dividing by F(n,k) turns the relation into an identity of rational functions, checked here exactly.
"""
import sympy as sp
n,k=sp.symbols('n k')
h=sp.Rational(1,2)
def rf(a,s): return sp.prod([a+i for i in range(s)])   # Gamma(a+s)/Gamma(a)
P13=sp.sympify(open('cert_XIII.txt').read()); P14=sp.sympify(open('cert_XIV.txt').read())
common_n = -rf(n+h,1)**10/rf(2*n,2)**5      # (-1) * Gamma(n+3/2)^10/Gamma(n+1/2)^10 * Gamma(2n)^5/Gamma(2n+2)^5
# XIII
rn13 = common_n*((2*k+3*n+3+h)/(2*k+3*n+h))*rf(k+n+h,1)**5*rf(k+4*n,4)/rf(k+2*n+1,2)**5*(k-n+h)
rk13 = ((2*k+3*n+2+h)/(2*k+3*n+h))*rf(k+n+h,1)**5*rf(k+4*n,1)/rf(k+2*n+1,1)**5/(k-n+3*h)
g13 = lambda kk: P13.subs(k,kk)/(n**5*(kk+2*n+1)**5*(4*kk+6*n+1))
lhs = rn13-1; rhs = rk13*g13(k+1)-g13(k)
print('XIII:', sp.simplify(sp.together(lhs-rhs))==0)
# XIV
rn14 = common_n*((2*k+n+1+h)/(2*k+n+h))*rf(k+3*n,3)/rf(k+n+1,1)**5*(k-2*n-h)*(k-2*n+h)
rk14 = ((2*k+n+2+h)/(2*k+n+h))*rf(k+h,1)**5*rf(k+3*n,1)/rf(k+n+1,1)**5/(k-2*n+3*h)
g14 = lambda kk: P14.subs(k,kk)/(n**5*(kk+n+1)**5*(4*kk+2*n+1))
lhs = rn14-1; rhs = rk14*g14(k+1)-g14(k)
print('XIV:', sp.simplify(sp.together(lhs-rhs))==0)
