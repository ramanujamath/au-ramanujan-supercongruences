import sympy as sp
from fractions import Fraction as Fr
from math import comb
n,k,e=sp.symbols('n k e')
# summand ratio-based check of certificate: sum_i a_i F(n+i,k) = G(n,k+1)-G(n,k), G=R*F
a=[(n+1)**2, -(2*e-1)*(2*n+3), -(n+2)**2]
R=2*k**3*(2*n+3)/((n-k+1)*(n-k+2))
# F(n+i,k)/F(n,k) and F(n,k+1)/F(n,k) for F=(-1)^k C(n,k)C(n+k,k)C(e+k-1,k)
def rn(i): return sp.prod([ (n+j+1+k)/(n+j+1-k) for j in range(i)])
rk=-(n-k)*(n+k+1)/(k+1)**2*(e+k)/(k+1)
lhs=sum(a[i]*rn(i) for i in range(3))
rhs=R.subs(k,k+1)*rk-R
print('certificate identity (rational):',sp.simplify(lhs-rhs)==0)
