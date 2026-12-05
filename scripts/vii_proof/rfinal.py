import sympy as sp
from fractions import Fraction as Fr
import au_padic_check as A
d=sp.symbols('d')
def c(k,a): return sp.prod([(a-i)*(-1-a-i) for i in range(k)])/sp.factorial(k)**2
def modp(x,p):
    x=sp.Rational(x); return int(x.p%p*pow(int(x.q%p),-1,p)%p)
ok=True
for N in range(1,9):   # recurrence identity, symbolic
    x=sp.symbols('x')
    lhs=sum(c(k,x)/k for k in range(1,N+1))-sum(c(k,x-1)/k for k in range(1,N+1))
    rhs=-2/x+2*sp.prod([i**2-x**2 for i in range(1,N+1)])/(sp.factorial(N)**2*x)
    ok&= sp.simplify(lhs-rhs)==0
print('shift identity holds symbolically for N=1..8:',ok)
for p in [13,17,19,23,29,31]:
    m=(p-1)//2
    S=sum(c(k,sp.Rational(-1,2)+d)/k for k in range(1,m+1))
    S2=sp.diff(S,d,2).subs(d,0)
    B=modp(sp.Rational(A.bern(p-3).numerator,A.bern(p-3).denominator),p)
    R=sum(sp.Rational(sp.binomial(2*k,k)**2,16**k*k)*sum(sp.Rational(1,(2*i-1)**2) for i in range(1,k+1)) for k in range(1,m+1))
    bm=lambda xx:2*sp.prod([i**2-xx**2 for i in range(1,m+1)])/(sp.factorial(m)**2*xx)
    xs=sp.symbols('xs'); b2=sp.diff(bm(xs),xs,2)
    bchk=all(modp(b2.subs(xs,j-sp.Rational(p,2)),p)==(-8*pow(j**3,-1,p))%p for j in range(1,m+1))
    print(p,'S\'\'(-1/2)==28B:',modp(S2,p)==(28*B)%p,'| -8R==S\'\'(-1/2):',modp(-8*R-S2,p)==0,'| b\'\'(x_j)==-8/j^3:',bchk)
