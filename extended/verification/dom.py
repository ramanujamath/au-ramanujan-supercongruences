from fractions import Fraction as Fr
from math import factorial as f, prod
from sympy import primerange
def poch(a,n): return prod((a+i for i in range(n)),start=Fr(1))
for p in primerange(7,40):
    m=(p-1)//2; c4=(-1)**m
    P=Fr(3*p**3*(p-1)*(3*p-4)*(3*p-2),8192)
    X=768*c4*poch(Fr(1,2),m)**5*(1-Fr(p,2))*poch(Fr(1,2),3*m-1)*P/(f(p-2)**4*m**5*(2-p))
    q=Fr(2**(p-1)-1,p)
    D=prod((1-Fr(p,u) for u in range(1,m+1)),start=Fr(1))
    E=lambda j: prod((1+Fr(j*p,i) for i in range(1,p)),start=Fr(1))
    Em=prod((1+Fr(p,i) for i in range(1,m)),start=Fr(1))
    Psi=D**3*E(1)*E(2)/(Em*(1+p*q)**8)
    ok1 = X==9*p**4*Fr(p-1,3*p-1)*Psi
    r=X/p**4-9
    v=0
    while r!=0 and r.numerator%p==0: r/=p; v+=1
    print(p,ok1,'v(X/p^4-9)=',v if X/p**4!=9 else 'inf')
