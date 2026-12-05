from fractions import Fraction as Fr
from math import factorial as f
from sympy import primerange, symbols, sympify, Rational
n_,k_=symbols('n k')
P=sympify(open('cert_XIV.txt').read())
def gh(N2):  # Gamma(N2/2)/sqrt(pi) for odd N2
    N=(N2-1)//2  # Gamma(N+1/2)
    if N>=0: return Fr(f(2*N),4**N*f(N))
    M=-N; return Fr((-4)**M*f(M),f(2*M))
def gi(N): return f(N-1)
def F14(n,k):
    return (-1)**n*gh(2*n+1)**10*Fr(4*k+2*n+1,2)*gh(2*k+1)**5*gi(k+3*n)/(gi(2*n)**5*gi(k+n+1)**5*gh(2*k-4*n+3))
def G14(n,k):
    Pv=Fr(str(P.subs({n_:n,k_:k})))
    return F14(n,k)*Pv/(n**5*(k+n+1)**5*(4*k+2*n+1))
def v(x,p):
    if x==0: return 99
    c=0; a,b=x.numerator,x.denominator
    while a%p==0: a//=p; c+=1
    while b%p==0: b//=p; c-=1
    return c
m_=lambda p:(p-1)//2
print('P14(m,-m) check', all(Fr(str(P.subs({n_:m_(p),k_:-m_(p)})))==Fr(3*p**3*(p-1)*(3*p-4)*(3*p-2),8192) for p in (7,11,13)))
for p in primerange(7,62):
    m=m_(p)
    vB=min(v(G14(m+t,-m),p) for t in range(1,m+1))
    vC=min(v(F14(p,-j),p) for j in range(1,m+1))
    print(p,vB,vC)
