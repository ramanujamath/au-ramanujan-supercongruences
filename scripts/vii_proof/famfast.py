import sympy as sp, itertools, sys
from fractions import Fraction as Fr
from math import comb, factorial
exec(open('famver.py').read().split("def run(")[0])
# truncated series in 2 params: dict (i,j)->Fr
def smul(A,B,cap):
    C={}
    for (a1,a2),x in A.items():
        for (b1,b2),y in B.items():
            i,j=a1+b1,a2+b2
            if i<=cap[0] and j<=cap[1]: C[(i,j)]=C.get((i,j),0)+x*y
    return C
def lin(c0,c1,var,cap):  # c0 + c1*param_var
    d={(0,0):Fr(c0)}
    if c1:
        key=(1,0) if var==0 else (0,1)
        if key[0]<=cap[0] and key[1]<=cap[1]: d[key]=Fr(c1)
    return d
def poch_series(a0,var,kk,cap):   # prod_{i<kk} (a0+i + param)
    S={(0,0):Fr(1)}
    for i in range(kk): S=smul(S,lin(a0+i,1,var,cap),cap)
    return S
def scal(S,c): return {k_:v*c for k_,v in S.items()}
def sadd(A,B):
    C=dict(A)
    for k_,v in B.items(): C[k_]=C.get(k_,0)+v
    return C
def fith(vals,w):
    ms=[mo for mo in monos(w) if sum(atoms[a][1] for a in mo)==w]
    cols=[(s_,mo) for s_ in (0,1) for mo in ms]
    xs=sorted(vals); rows=[];rhs=[]
    for x in xs:
        av=atomval(x); r=[]
        for s_,mo in cols:
            v=Fr((-1)**x) if s_ else Fr(1)
            for a_ in mo: v*=av[atoms[a_][0]]
            r.append(v)
        rows.append(r); rhs.append(vals[x])
    M=sp.Matrix(rows); b=sp.Matrix(rhs)
    try:
        sol,par=M.gauss_jordan_solve(b); sol=sol.subs({t:0 for t in par})
    except ValueError: return None
    E=0
    for i,(s_,mo) in enumerate(cols):
        if sol[i]!=0:
            t=sol[i]*(sg if s_ else 1)
            for a_ in mo: t*=atoms[a_][0]
            E+=t
    return sp.expand(E)
def run2(name,term,params,subst,targets,maxn=30):
    cap=[max(t[i] for t in targets) for i in range(2)]
    need=sorted({idx for t in targets for idx in itertools.product(range(t[0]+1),range(t[1]+1))},key=sum)
    data={idx:{} for idx in need}
    for x in range(1,maxn):
        tot={}
        for kk in range(0,x+1): tot=sadd(tot,term(x,kk,cap))
        for idx in need: data[idx][x]=tot.get(idx,Fr(0))
    forms={}
    for idx in need:
        E=fith(data[idx],sum(idx))
        if E is None: print(name,idx,'FIT FAILED'); return None
        forms[idx]=E
    cert,a=parse_rec(f'rec_{name}.txt')
    a=[sp.Poly(sp.expand(ai.subs(subst)),*params) for ai in a]
    shifted={(idx,i):S(forms[idx],i) for idx in need for i in range(len(a))}
    ok=True
    for idx in need:
        expr=0
        for i,ai in enumerate(a):
            for beta in need:
                d=(idx[0]-beta[0],idx[1]-beta[1])
                if d[0]<0 or d[1]<0: continue
                c=ai.coeff_monomial(params[0]**d[0]*params[1]**d[1])
                if c!=0: expr+=c*shifted[(beta,i)]
        if sp.simplify(sp.together(sp.expand(expr)))!=0: ok=False; print(name,idx,'recurrence FAILS')
    print(name,'recurrence verified at all needed orders:',ok)
    for idx in need: print('   ',name,idx,'=',forms[idx])
    return forms
Kx=lambda x,kk:(-1)**kk*comb(x,kk)*comb(x+kk,kk)
def Ce(kk,cap): return scal(poch_series(0,0,kk,cap),Fr(1,factorial(kk)))   # (e)_k/k!
fams={
 'F2':(lambda x,kk,cap: scal(smul(smul(Ce(kk,cap),poch_series(1,1,kk,cap),cap),{k_:v*(-1)**k_[1] for k_,v in poch_series(1,1,kk,cap).items()},cap),Fr(Kx(x,kk),factorial(kk)**2)),[e,f],{},[(1,2)]),
 'F3':(lambda x,kk,cap: scal(smul(Ce(kk,cap),poch_series(1,1,kk,cap),cap),Fr(Kx(x,kk),factorial(kk))),[e,g],{},[(1,2)]),
 'F4':(lambda x,kk,cap: scal(smul(Ce(kk,cap),poch_series(Fr(1,2),1,kk,cap),cap),Fr(Kx(x,kk),1)/(sp.Mul(*[Fr(1,2)+i for i in range(kk)]) if kk else 1)),[e,g],{h:g-sp.Rational(1,2)},[(1,1)]),
 'F5':(lambda x,kk,cap: scal(smul(Ce(kk,cap),poch_series(x+1,1,kk,cap),cap),Fr((-1)**kk*comb(x,kk),factorial(kk))),[e,f],{},[(1,2),(2,1)]),
 'F6':(lambda x,kk,cap: scal(smul(smul(Ce(kk,cap),Ce(kk,cap),cap),poch_series(x+1,1,kk,cap),cap),Fr((-1)**kk*comb(x,kk),factorial(kk))),[e,f],{},[(2,1)]),
}
for nm in (sys.argv[1:] or list(fams)):
    t,params,sub,targ=fams[nm]; run2(nm,t,params,sub,targ)
