from fractions import Fraction as Fr
from math import comb
from sympy import primerange, legendre_symbol as ls, bernoulli
def chi(a): return [0,1,-1][a%3]
def L3(p):
    n=p-2
    return -sum(chi(a)*Fr(str(bernoulli(n,Fr(a,3)))) for a in (1,2))*Fr(3)**(n-1)/n
def md(f,p): return f.numerator*pow(f.denominator,-1,p)%p
for p in primerange(13,70):
    m=(p-1)//2; c3=ls(-3%p,p)
    q=Fr(pow(2,p-1)-1,p); q3=Fr(pow(3,p-1)-1,p); L=L3(p)
    Hm=sum(Fr(1,i) for i in range(1,m+1))
    def f(j):
        a=Fr(comb(2*j,j),3**j)
        Hj=sum(Fr(1,i) for i in range(1,j+1)); H2j=sum(Fr(1,i) for i in range(1,2*j+1))
        return a*(-4*Hm-2*H2j+4*Hj-Fr(2,j))/j
    Rh=sum(f(j) for j in range(1,m+1)); Rf=sum(f(j) for j in range(1,p))
    tail=sum(Fr(comb(2*j,j),3**j)/(p*j) for j in range(m+1,p))
    # T
    S=Fr(0);H=Fr(0);O=Fr(0)
    for k in range(m):
        if k: H+=Fr(1,k); O+=Fr(1,2*k-1)
        S+=comb(2*k,k)*Fr(3,16)**k/(2*k+1)*(-H+6*O+Fr(4,2*k+1))
    print(p, md(Rh-(10*c3*L+8*q*q3+q3*q3),p), md(Rf-(8*q*q3+q3*q3),p), md(tail-5*c3*L,p), md(tail+5*c3*L,p), md(S+Fr(c3,2)*Rh,p))
