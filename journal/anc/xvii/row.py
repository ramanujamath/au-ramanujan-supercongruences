from fractions import Fraction as Fr
from math import factorial
from sympy import primerange, bernoulli, euler
def poch(a,n):
    r=Fr(1)
    for i in range(n): r*=a+i
    return r
def Fhat(p,k):
    h=Fr(1,2)
    num=(2*k+1)*p**3*(2*p-1)*(p-k)**2*poch(h,p)**4*poch(h-2*k,p)**2*poch(h+2*k,p)**2
    den=(4*k+3-2*p)**2*(4*k+1-2*p)**2*factorial(2*p)*factorial(p)**2*16**p*factorial(p-k)**2*factorial(p+k)**2
    return num/den
def tn(n):
    h=Fr(1,2); return poch(h,n)**7/factorial(n)**7*(6*n+1)*(28*n*n+8*n+1)/Fr(64)**n
def vp(x,p):
    x=Fr(x); v=0; n,d=x.numerator,x.denominator
    if n==0: return 99
    while n%p==0: n//=p; v+=1
    while d%p==0: d//=p; v-=1
    return v
def modpk(x,p,k):
    x=Fr(x); M=p**k; return x.numerator*pow(x.denominator,-1,M)%M
def Pr(b,c,p,strict=False):  # prod_{i<=b}(1+c p/i)  (i<b if strict)
    r=Fr(1)
    for i in range(1,(b if not strict else b-1)+1): r*=1+Fr(c*p,i)
    return r
def Ej(j,p): return Pr(p-1,j,p)
def W(p,k):
    K=4*k; u=K//p
    if u==0:
        return Ej(1,p)**5*Pr(K,2,p)**2*Pr(p-K,1,p)**2*Pr(k,-1,p)**2*Pr(2*k,-1,p,True)**2/(Pr(k,1,p)**2*Pr(2*k,1,p)**2*Pr(K,-1,p,True)**2)
    if u==1:
        n=K-p
        return Ej(1,p)**5*Ej(2,p)**2*(1-Fr(p,K))**2*Pr(n,3,p)**2*Pr(k,-1,p)**2*Pr(2*k,-1,p,True)**2/(Pr(n,-1,p,True)**2*Pr(k,1,p)**2*Pr(2*k,1,p)**2)
    n=K-u*p; j=2*k-p
    if u==2:
        return Ej(1,p)**3*Ej(2,p)**2*Ej(3,p)**2*Pr(n,4,p)**2*Pr(k,-1,p)**2/(Pr(j,2,p)**2*Pr(k,1,p)**2)
    return Ej(1,p)**3*Ej(2,p)**2*Ej(3,p)**2*Ej(4,p)**2*Pr(n,5,p)**2*Pr(k,-1,p)**2/(Pr(j,2,p)**2*Pr(n,1,p)**2*Pr(k,1,p)**2)
def U(p,k): return -Fhat(p,k)*512*(4*k+1-2*p)**2*(4*k+3-2*p)**2/(p**5*(2*k+1))
def U(p,k): return -Fhat(p,k)*512*(4*k+1-2*p)**2*(4*k+3-2*p)**2/(p**5*(2*k+1))
