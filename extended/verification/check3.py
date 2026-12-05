from fractions import Fraction as Fr
from math import factorial as f
from sympy import primerange
h=Fr(1,2)
def poch(a,n):
    r=Fr(1)
    if n>=0:
        for i in range(n): r*=a+i
        return r
    for i in range(-n): r*=a+n+i
    return 1/r
def G(n,k):
    return 128*n*n*(-1)**k*poch(h,n)*poch(h,n+k)*poch(h,n-k)**2/(Fr(16)**n*f(n)**2*f(2*n-k)*(2*n+2*k-1))
def v(x,p):
    c=0;a,b=x.numerator,x.denominator
    if a==0: return 99
    while a%p==0:a//=p;c+=1
    while b%p==0:b//=p;c-=1
    return c
for p in primerange(7,60):
    m=(p-1)//2;c4=(-1)**m;q=Fr(2**(p-1)-1,p)
    cl=[(G(p,m+1),-c4*p/(1+p*q)**3),(G(p,p+m+1),6*c4*p/(1+p*q)**5),(G(p,p),3*p*p*(1+p*(4-10*q))),(G(p,2*p),-30*p*p*(1+p*(6-8*q)))]
    print(p,[ (v(a,p),v(a-b,p)) for a,b in cl])
