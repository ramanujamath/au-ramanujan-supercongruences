import sympy as sp, sys, time, pickle
from fractions import Fraction as Fr
from math import comb
from ct2 import *
from verify import *
CLOSED={
 'Hk/k': 2*hn2,
 'H2k_/k': 2*hn2-H2n,
 'H2k/k': -2*H3n,
 'Hk2/k': 2*H3n-4*hn3+8*Nn,
 'Hk/k2': 4*Hn*hn2+2*hn3-4*Nn,
 'HkHnk/k': 2*Hn*hn2-5*hn3+6*Nn,
 'A3': -2*Hn**3+4*Hn*H2n-2*H3n+4*Hn*hn2-6*hn3+4*Nn,
 'A4': -2*Hn**3+2*Hn*H2n-H3n+4*Hn*hn2+2*hn3-4*Nn,
}
W={'Hk/k':(Hk/k,[Hk],1),'H2k_/k':(H2k_/k,[H2k_,Hk],1),'H2k/k':(H2k/k,[H2k],1),'Hk2/k':(Hk**2/k,[Hk,H2k],2),
   'Hk/k2':(Hk/k**2,[Hk],1),'HkHnk/k':(Hk*Hnk/k,[Hk,Hnk],2),'A3':((Hnk**2-H2nk)/k,[Hnk,H2nk],2),'A4':(Hnk/k**2,[Hnk],1)}
def numA(name,N):
    def H(a,r=1): return sum(Fr(1,i**r) for i in range(1,a+1))
    tot=Fr(0)
    for kk in range(1,N+1):
        K=(-1)**kk*comb(N,kk)*comb(N+kk,kk)
        wv={'Hk/k':H(kk)/kk,'H2k_/k':H(2*kk)/kk,'H2k/k':H(kk,2)/kk,'Hk2/k':H(kk)**2/kk,'Hk/k2':H(kk)/kk**2,
            'HkHnk/k':H(kk)*H(N+kk)/kk,'A3':(H(N+kk)**2-H(N+kk,2))/kk,'A4':H(N+kk)/kk**2}[name]
        tot+=K*wv
    return tot
def numC(name,N):
    def H(a,r=1): return sum(Fr(1,i**r) for i in range(1,a+1))
    def h(a,r): return sum(Fr((-1)**i,i**r) for i in range(1,a+1))
    NN=sum(Fr((-1)**i,i*i)*H(i) for i in range(1,N+1))
    vals={Hn:H(N),H2n:H(N,2),H3n:H(N,3),hn2:h(N,2),hn3:h(N,3),Nn:NN}
    e=CLOSED[name].subs({s:sp.Rational(v.numerator,v.denominator) for s,v in vals.items()})
    return Fr(int(sp.numer(e)),int(sp.denom(e)))
def prove(name,J,dc,dk,dn,ed):
    w,syms,gdeg=W[name]
    sub,free,cj,g,lhs=find_rec(w,syms,gdeg,J=J,dc=dc,dk=dk,dn=dn,extra_den=ed)
    free=sorted(free,key=str)
    for f0 in free:
        assign={f:(1 if f==f0 else 0) for f in free}
        cjs=[sp.factor(sp.sympify(c).subs(sub).subs(assign)) for c in cj]
        if any(c!=0 for c in cjs): break
    gs=sp.together(g.subs(sub).subs(assign))
    ok1,ok2=verify(w,CLOSED[name],J,cjs,gs)
    init=all(numA(name,N)==numC(name,N) for N in range(1,J+1))
    cJ=sp.factor(cjs[J])
    return dict(name=name,J=J,ok_telescoping=ok1,ok_boundary=ok2,init=init,cJ=cJ,c=cjs,g=gs)
if __name__=='__main__':
    name=sys.argv[1]; J,dc,dk,dn=map(int,sys.argv[2:6]); ed={'1':1,'k':k,'kn':k*(n+1)**2*(n+2)**2*(n+3)**2,'k2':k**2}[sys.argv[6]]
    t=time.time(); r=prove(name,J,dc,dk,dn,ed)
    print(name,{x:r[x] for x in ['J','ok_telescoping','ok_boundary','init','cJ']},round(time.time()-t,1),flush=True)
    pickle.dump(r,open('cert_%s.pkl'%name.replace('/','_'),'wb'))
