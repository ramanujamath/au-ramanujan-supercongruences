import sympy as sp, itertools, re, sys
from fractions import Fraction as Fr
from math import comb, factorial
exec(open('halg.py').read())
A1=sp.Symbol('A1')
def S1(E):
    m=n+1
    return E.subs({n:m,H1:H1+1/m,H2:H2+1/m**2,H3:H3+1/m**3,H4:H4+1/m**4,A1:A1-sg/m,
                   A2:A2-sg/m**2,A3:A3-sg/m**3,N:N-sg*(H1+1/m)/m**2,sg:-sg},simultaneous=True)
def S(E,i):
    for _ in range(i): E=S1(E)
    return E
k,e,f,g,h=sp.symbols('k e f g h')
def parse_rec(fn):
    s=open(fn).read().replace('\\\n','').replace('\n','').strip()
    s=s.replace('^','**')
    obj=sp.sympify(s,locals={'n':n,'k':k,'e':e,'f':f,'g':g,'h':h})
    return obj[0][0], list(obj[0][1])
atoms={'H1':(H1,1),'H2':(H2,2),'H3':(H3,3),'A1':(A1,1),'A2':(A2,2),'A3':(A3,3),'N':(N,3)}
def atomval(x):
    Hn=lambda r:sum(Fr(1,i**r) for i in range(1,x+1)); An=lambda r:sum(Fr((-1)**i,i**r) for i in range(1,x+1))
    return {H1:Hn(1),H2:Hn(2),H3:Hn(3),H4:Hn(4),A1:An(1),A2:An(2),A3:An(3),N:sum(Fr((-1)**i,i*i)*Hn.__call__(1) if False else Fr((-1)**i,i*i)*sum(Fr(1,j) for j in range(1,i+1)) for i in range(1,x+1)),sg:(-1)**x}
def monos(w):
    names=list(atoms); res=[]
    def rec(st,cur,ww):
        res.append(cur)
        for i in range(st,len(names)):
            if ww+atoms[names[i]][1]<=w: rec(i,cur+[names[i]],ww+atoms[names[i]][1])
    rec(0,[],0); return res
def fit(vals,w):   # vals: dict x->Fr ; find closed form
    ms=monos(w); cols=[(s,mo) for s in (0,1) for mo in ms]
    xs=sorted(vals); rows=[];rhs=[]
    for x in xs:
        av=atomval(x); r=[]
        for s,mo in cols:
            v=Fr((-1)**x) if s else Fr(1)
            for a in mo: v*=av[atoms[a][0]]
            r.append(v)
        rows.append(r); rhs.append(vals[x])
    M=sp.Matrix(rows); b=sp.Matrix(rhs)
    try:
        sol,par=M.gauss_jordan_solve(b); sol=sol.subs({t:0 for t in par})
    except ValueError: return None
    E=0
    for i,(s,mo) in enumerate(cols):
        if sol[i]!=0:
            t=sol[i]*(sg if s else 1)
            for a in mo: t*=atoms[a][0]
            E+=t
    return sp.expand(E)
def run(name,summand_factors,params,subst,targets,maxn=26):
    # summand_factors(x,kk) -> sympy expr polynomial in params (exact rationals)
    cert,a=parse_rec(f'rec_{name}.txt')
    a=[sp.expand(ai.subs(subst)) for ai in a]
    # orders closure
    need=set()
    for t in targets:
        for idx in itertools.product(*[range(ti+1) for ti in t]): need.add(idx)
    need=sorted(need,key=sum)
    maxdeg=[max(t[i] for t in targets) for i in range(len(params))]
    # numeric coefficient sums
    data={idx:{} for idx in need}
    for x in range(1,maxn):
        tot=0
        for kk in range(0,x+1): tot+=summand_factors(x,kk)
        P=sp.Poly(sp.expand(tot),*params)
        for idx in need:
            c=P.coeff_monomial(sp.prod([p**i for p,i in zip(params,idx)]))
            data[idx][x]=Fr(int(sp.Rational(c).p),int(sp.Rational(c).q))
    forms={}
    for idx in need:
        w=sum(idx)+1
        E=fit(data[idx],w)
        if E is None: print(name,idx,'FIT FAILED'); return None
        forms[idx]=E
    # symbolic recurrence check at each needed order
    Tn=[sum(forms[idx]*sp.prod([p**i for p,i in zip(params,idx)]) for idx in need)]
    ok=True
    for idx in need:
        mon=sp.prod([p**i for p,i in zip(params,idx)])
        expr=0
        for i,ai in enumerate(a):
            Ti=S(Tn[0],i)
            expr+=ai*Ti
        expr=sp.expand(expr)
        coeff=sp.Poly(expr,*params).coeff_monomial(mon)
        if sp.simplify(coeff)!=0: ok=False; print(name,idx,'recurrence FAILS')
    print(name,'all orders verified:',ok)
    return forms
