from fw import E, Li
from fractions import Fraction as Fr
from math import comb
from sympy import primerange
def md(f,p): return f.numerator*pow(f.denominator,-1,p)%p
out=[]
for p in primerange(13,60):
    w=E(0,1,p); one=E(1,0,p); x=one/3; al=(2+w)/3; be=(1-w)/3
    H=Fr(0); s=E(0,0,p)
    for k in range(1,p):
        H+=Fr(1,2*k-1)+Fr(1,2*k)
        c=Fr(comb(2*k,k))*H/k
        s=s+E(md(c,p),0,p)*x**k
    t=(2*x-al)**p*Li(2,-be/al,p)+2*al**p*Li(2,be/al,p)
    out.append((p,s==t))
print(out)
