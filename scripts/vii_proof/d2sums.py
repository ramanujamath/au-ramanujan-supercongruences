exec(open('zfit.py').read().split("K=lambda p")[0])
from math import comb
import subprocess
primes=[p for p in A.primes(13,150)]
qx=lambda p:Fr(2**(p-1)-1,p)
Bx=lambda p:A.bern(p-3)
def Ex(p):
    E=[1]
    for k in range(1,p-2):
        E.append(0 if k%2 else -sum(comb(k,i)*E[i] for i in range(0,k,2)))
    return Fr(E[p-3])
basis.clear()
basis.update({'1':lambda p:1,'q2':lambda p:unitmod(qx(p),p,0),'q2^2':lambda p:unitmod(qx(p)**2,p,0),'q2^3':lambda p:unitmod(qx(p)**3,p,0),'B':lambda p:unitmod(Bx(p),p,0),'E':lambda p:unitmod(Ex(p),p,0),'(-1/p)E':lambda p:A.kron(-4,p)*unitmod(Ex(p),p,0)%p})
exact={'1':lambda p:Fr(1),'q2':qx,'q2^2':lambda p:qx(p)**2,'q2^3':lambda p:qx(p)**3,'B':Bx,'E':Ex,'(-1/p)E':lambda p:A.kron(-4,p)*Ex(p)}
import io,contextlib,re
def fitget(name,res):
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf): fit(name,res)
    out=buf.getvalue().strip(); print(out)
    terms=re.findall(r'\(([-0-9/]+)\)([^ ]+)',out.split('≡')[1])
    return {nm:Fr(c) for c,nm in terms}
def peel(name,vals,orders):
    cur=dict(vals)
    for e in range(orders):
        co=fitget(f'{name} [p^{e}]',{p:unitmod(x,p,e) for p,x in cur.items()})
        cur={p:x-p**e*sum(c*exact[nm](p) for nm,c in co.items()) for p,x in cur.items()}
H=lambda s:sum(Fr(1,i) for i in range(1,s+1)); O=lambda s:sum(Fr(1,2*i-1) for i in range(1,s+1))
L=lambda s:Fr(comb(2*s,s)**2,16**s*s)
data={p:[(L(s),H(s),O(s),s) for s in range(1,(p-1)//2)] for p in primes}
peel('S0=sum L_s',{p:sum(l for l,_,_,_ in d) for p,d in data.items()},3)
peel('SH=sum L_s H_s',{p:sum(l*h for l,h,_,_ in d) for p,d in data.items()},2)
peel('SO=sum L_s O_s',{p:sum(l*o for l,_,o,_ in d) for p,d in data.items()},2)
peel('S1=sum L_s/s',{p:sum(l/s for l,_,_,s in d) for p,d in data.items()},2)
H2=lambda s:sum(Fr(1,i*i) for i in range(1,s+1)); O2=lambda s:sum(Fr(1,(2*i-1)**2) for i in range(1,s+1))
def eps(s,q): h,o=H(s),O(s); return -6*q+h-2*o-Fr(3,2*s)
def eps2(s,q):
    h,o=H(s),O(s); return (Fr(1,2)*h*h-2*h*o+2*o*o-Fr(3,4)*H2(s)-O2(s)-Fr(3,2)*h/s+3*o/s+Fr(9,4)/s**2
                           -6*q*h+12*q*o+9*q/s+21*q*q)
X1={};X2={}
for p in primes:
    q=qx(p); m=(p-1)//2
    X1[p]=sum(L(s)*eps(s,q) for s in range(1,m)); X2[p]=sum(L(s)*eps2(s,q) for s in range(1,m))
peel('X1=sum L eps',X1,2)
peel('X2=sum L eps2',X2,1)
# reassemble D2 mod p^6 and compare with exact
ok=True
for p in primes:
    m=(p-1)//2; S0=sum(L(s) for s in range(1,m))
    approx=Gc(p,m+1)+Fr(3,2)*p**3*(S0+p*X1[p]+p*p*X2[p])
    exactD2=sum(Gc(p,k) for k in range(m+1,p))
    if (approx-exactD2).numerator % p**6: ok=False
print('D2 == G(p,m+1) + (3/2)p^3 [S0 + p X1 + p^2 X2]  mod p^6 for 13<=p<150:',ok)
