import sympy as sp, random, itertools
from ct import *
def rho(j):
    r=sp.Integer(1)
    for i in range(j): r*= (n+i+1+k)/(n+i+1-k)
    return r
def shift_nj(e,j):
    for _ in range(j): e=shift_n(e)
    return e
def find_rec(w, gsyms, gdeg, J=2, dc=2, dk=3, dn=3, E=0, extra_den=1, seed=1):
    cs=[[sp.Symbol('a%d_%d'%(j,i)) for i in range(dc+1)] for j in range(J+1)]
    cj=[sum(c*n**i for i,c in enumerate(row)) for row in cs]
    lhs=sum(cj[j]*rho(j)*shift_nj(w,j) for j in range(J+1))
    ms=monos(gsyms,gdeg); unknowns=[c for row in cs for c in row]; g=0
    den=sp.prod([(k-n-1-i) for i in range(J)])*extra_den
    for M in ms:
        P=0
        for i in range(dk+1):
            for jj in range(dn+1):
                c=sp.Symbol('c%d'%len(unknowns)); unknowns.append(c); P+=c*k**i*n**jj
        g+=P/den*M
    rhs=Kk*shift_k(g)-g
    diff=sp.together(lhs-rhs)
    num=sp.expand(sp.numer(diff))
    allsyms=[Hk,H2k,Hnk,H2nk,H2k_,Hn]
    poly=sp.Poly(num,*allsyms)
    rnd=random.Random(seed); eqs=[]
    for mono,coef in poly.terms():
        for _ in range(len(unknowns)//max(1,len(poly.terms()))+15):
            nv=sp.Rational(rnd.randint(3,900),rnd.randint(2,53)); kv=sp.Rational(rnd.randint(3,900),rnd.randint(2,53))
            eqs.append(sp.expand(coef.subs({n:nv,k:kv})))
    sol=sp.linsolve(eqs,unknowns)
    if not sol: return None
    s=list(sol)[0]
    free=set().union(*[sp.sympify(v).free_symbols for v in s]) & set(unknowns)
    return dict(zip(unknowns,s)), free, cj, g, lhs
if __name__=='__main__':
    import time; t=time.time()
    r=find_rec(Hk/k,[Hk],1,J=1,dc=2,dk=3,dn=2)
    print(time.time()-t)
    if r:
        sub,free,cj,g,lhs=r; print('free',free); print([sp.factor(sp.sympify(c).subs(sub)) for c in cj])
