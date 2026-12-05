import sys; sys.path.insert(0,'/home/claude/w')
from fractions import Fraction as Fr
from sympy import primerange, bernoulli
def md(x,p): x=Fr(x); return x.numerator*pow(x.denominator,-1,p)%p
def Lam1(p):
    m=(p-1)//2; inv=lambda a:pow(a%p,-1,p)
    Hs=[0]*(4*p+1)
    for i in range(1,4*p+1): Hs[i]=(Hs[i-1]+(inv(i) if i%p else 0))%p
    q=md(Fr(pow(2,p-1)-1,p),p); L=0
    for k in range(1,p):
        if (4*k+1)%p==0 or (4*k+3)%p==0 or k==m: continue
        Qk=Fr(1,16) if 4*k<p else (Fr(9,16) if 4*k<3*p else Fr(225,16))
        w=md(Qk,p)*(2*k+1)*inv((4*k+1)**2*(4*k+3)**2)%p
        if 2*k<p: A1=(-2-2*inv(k)-20*q+2*(2*Hs[4*k]+2*Hs[4*k-1]-Hs[2*k-1]-Hs[2*k]-Hs[k-1]-Hs[k]))%p
        else:
            j=2*k-p; A1=(-2-2*inv(k)-20*q+2*(4*Hs[2*j]-2*Hs[j]-Hs[k-1]-Hs[k]))%p
        L=(L+w*A1)%p
    return L,q
bad=[]
for p in primerange(13,600):
    L,q=Lam1(p); c4=1 if p%4==1 else -1
    B=md(Fr(str(bernoulli(p-3))) if False else Fr(bernoulli(p-3).p,bernoulli(p-3).q),p)
    lam=(md(Fr(809,576),p)-md(Fr(5,4),p)*c4+md(Fr(5,36),p)*q+md(Fr(13,8),p)*c4*q+md(Fr(127,64),p)*c4*B)%p
    if L!=lam: bad.append(p)
print('bad',bad,'max p',p)
