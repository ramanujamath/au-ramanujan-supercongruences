from fractions import Fraction as Fr
from sympy import bernoulli, Symbol, primerange
from math import comb
x=Symbol('x')
def chi(a): return [0,1,-1][a%3]
def L3(p):
    n=p-2
    B=sum(chi(a)*Fr(str(bernoulli(n,Fr(a,3)))) for a in (1,2))*Fr(3)**(n-1)
    return -B/n
def md(fr,p): return fr.numerator*pow(fr.denominator,-1,p)%p
for p in primerange(13,80):
    m=(p-1)//2
    U=sum(Fr(16,3)**j/(j*(2*j-1)*comb(2*j,j)) for j in range(1,m+1))
    L=L3(p)
    s=sum(Fr(chi(k),k*k) for k in range(1,p))
    print(p, md(U-5*L,p), md(s-Fr(3,2)*L,p))
print('check2')
from sympy import legendre_symbol as ls
for p in primerange(13,90):
    m=(p-1)//2; c3=ls(-3%p,p) if p>3 else 0
    U=sum(Fr(16,3)**j/(j*(2*j-1)*comb(2*j,j)) for j in range(1,m+1))
    H=sum(Fr(1,k*k) for k in range(1,p//6+1))
    print(p, md(U-Fr(2,9)*c3*H,p), md(H-Fr(45,2)*c3*L3(p),p))
