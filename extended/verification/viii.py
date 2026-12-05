from fractions import Fraction as Fr
from math import comb, prod
from sympy import primerange
def P(it): return prod(it,start=Fr(1))
def beta(n,k): return Fr(comb(2*k,k)**3*comb(2*n,n)**4*comb(4*n-2*k,2*n-k),2**(16*n+4*k)*comb(2*n,k)*comb(n+k,n)**2)
def F(n,k): return Fr(512*(-1)**k*n**3,4*n-2*k-1)*beta(n,k)
def v(x,p):
    c=0;a,b=x.numerator,x.denominator
    if a==0: return 99
    while a%p==0:a//=p;c+=1
    while b%p==0:b//=p;c-=1
    return c
for p in primerange(11,50):
    m=(p-1)//2; q=Fr(2**(p-1)-1,p)
    D=P(1-Fr(p,u) for u in range(1,m+1)); F1=P(1+Fr(p,u) for u in range(1,m+1))
    E=lambda j:P(1+Fr(j*p,i) for i in range(1,p))
    K=Fr(3,8)*p**3*E(1)**4*E(2)*D**3/(F1**3*(1+p*q)**18)
    ok=True; okU=True
    for s in range(1,m):
        a=[2*l-1 for l in range(1,s+2)]
        S=P(1+Fr(3*p,i) for i in range(1,2*s+2))*P(1-Fr(p,j) for j in range(1,2*s+1))**-3*P((1-Fr(p,a[l]))**3*(1-Fr(3*p,a[l]))**2 for l in range(s))/P(1+Fr(3*p,x) for x in a)/(1+Fr(3*p,2*s))
        L=Fr(comb(2*s,s)**2,16**s*s)
        ok&= F(p,m-s)==K*L*S
        H=sum(Fr(1,i) for i in range(1,s+1)); O=sum(Fr(1,2*i-1) for i in range(1,s+1))
        H2=sum(Fr(1,i*i) for i in range(1,s+1)); O2=sum(Fr(1,(2*i-1)**2) for i in range(1,s+1))
        e=10*q+3*(H-2*O)-Fr(3,2*s); e2=e*e/2-5*q*q-Fr(3,4)*H2-9*O2+Fr(9,8*s*s)
        U=F(p,m-s)/(Fr(3,8)*p**3*(1+p*q)**-16*L)
        okU&= v(U-1-p*e-p*p*e2,p)>=3
    print(p,ok,okU, v(K/(Fr(3,8)*p**3*(1+p*q)**-6)-1,p))
