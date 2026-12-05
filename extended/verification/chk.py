from fw import E, Li
from math import comb
from sympy import primerange
res=[]
for p in primerange(13,60):
    w=E(0,1,p); one=E(1,0,p)
    x=one/3; al=(2+w)/3; be=(1-w)/3; sq=(1+2*w)/3
    assert al+be==one and al*be==x
    m=(p-1)//2
    a=[None]+[E(comb(2*k,k),0,p)*x**k for k in range(1,p)]
    H=[0]*(2*p); 
    for k in range(1,2*p): H[k]=H[k-1]+ (pow(k,-1,p) if k%p else None) if False else 0
    # harmonic mod p only for k<p
    Hk=[E(0,0,p)]
    for k in range(1,p): Hk.append(Hk[-1]+pow(k,-1,p))
    s8=sum((a[k]/k for k in range(1,p)),E(0,0,p))
    s9=sum((a[k]/(k*k) for k in range(1,p)),E(0,0,p))
    s13=sum((a[k]*Hk[k]/k for k in range(1,p)),E(0,0,p))
    ok8= s8==Li(1,al,p)+Li(1,be,p)
    ok9= s9==2*Li(2,al,p)+2*Li(2,be,p)
    t13=2*((one-4*x)**m*sq)*(Li(2,al/sq,p)-Li(2,-be/sq,p))
    ok13= s13==t13
    res.append((p,ok8,ok9,ok13))
print(res)
