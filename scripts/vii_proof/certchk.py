from fractions import Fraction as Fr
from math import comb
K=lambda n,k:(-1)**k*comb(n,k)*comb(n+k,k)
def F(n,s): return sum(Fr(K(n,k),k**s) for k in range(1,n+1))
def H(n,s=1): return sum(Fr(1,i**s) for i in range(1,n+1))
closed={1:lambda n:-2*H(n),2:lambda n:-2*H(n)**2,3:lambda n:-Fr(4,3)*H(n)**3-Fr(2,3)*H(n,3),4:lambda n:-Fr(2,3)*H(n)**4-Fr(4,3)*H(n)*H(n,3)}
for s in (2,3,4):
    bd=[]
    for n in range(1,12):
        rec=F(n+1,s)-F(n,s)-sum(Fr(2,(n+1)**j)*F(n,s-j) for j in range(1,s))
        bd.append(rec*(n+1)**s)
    print(f's={s}: [F(n+1)-F(n)-sum 2/(n+1)^j F_(s-j)(n)]*(n+1)^s =',set(bd))
    ok=all(closed[s](n+1)-closed[s](n)-sum(Fr(2,(n+1)**j)*closed[s-j](n) for j in range(1,s))==Fr(list(set(bd))[0],(n+1)**s) for n in range(1,12))
    print('   closed form satisfies same recurrence & boundary:',ok)
