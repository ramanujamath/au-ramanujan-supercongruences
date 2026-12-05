from engine import *
def halfpos(twoN, N, Nval):   # (1/2)_N = (2N)!/(4^N N!)
    z=mul(fact(*twoN),fact(*N),-1); z['two']-=2*Nval; return z
def halfneg(j2, j, jval):      # (1/2)_{-j} = (-4)^j j!/(2j)!
    z=mul(fact(*j),fact(*j2),-1); z['two']+=2*jval; return z
def base(sgn):
    z=num(128*sgn); z['P']+=2
    z=mul(z,halfpos((2,'r',0),(1,'r',0),p))       # (1/2)_p
    z['two']-=4*p                                 # 16^p
    z=mul(z,fact(1,'r',0),-2)                     # p!^2
    return z
res={}
# k=m+1: (-1)^k = -c4 ; (1/2)_{p+m+1}: 2N=3p+1, N=p+m+1 ; (1/2)_{m-1}: 2N=p-3, N=m-1 ; (2p-k)!=(p+m-1)! ; 2p+2k-1=3p
z=base(-c4)
z=mul(z,halfpos((3,'r',1),(1,'m',1),p+m+1))
z=mul(z,halfpos((0,'P',0),(0,'m',0),m),2)
z=mul(z,fact(1,'m',0),-1); z=mul(z,num(3*p),-1)
res['m+1']=(z,-c4*p/(1+p*q)**3)
# k=p+m+1: (-1)^k = c4 ; (1/2)_{2p+m+1}: 2N=5p+1, N=2p+m+1 ; (1/2)_{-(m+1)}: j=m+1, 2j=p+1 ; (2p-k)!=m! ; 5p
z=base(c4)
z=mul(z,halfpos((5,'r',1),(2,'m',1),2*p+m+1))
z=mul(z,halfneg((1,'r',1),(0,'m',1),m+1),2)
z=mul(z,fact(0,'m',0),-1); z=mul(z,num(5*p),-1)
res['p+m+1']=(z,6*c4*p/(1+p*q)**5)
# k=p: (-1)^p=-1 ; (1/2)_{2p}: (4p)!,(2p)! ; (1/2)_0=1 ; (2p-k)!=p! ; 4p-1
z=base(-1)
z=mul(z,halfpos((4,'r',0),(2,'r',0),2*p))
z=mul(z,fact(1,'r',0),-1); z=mul(z,num(4*p-1),-1)
res['p']=(z,3*p**2*(1+p*(4-10*q)))
# k=2p: sign +1 ; (1/2)_{3p}: (6p)!,(3p)! ; (1/2)_{-p}: j=p, 2j=2p ; 0! ; 6p-1
z=base(1)
z=mul(z,halfpos((6,'r',0),(3,'r',0),3*p))
z=mul(z,halfneg((2,'r',0),(1,'r',0),p),2)
z=mul(z,num(6*p-1),-1)
res['2p']=(z,-30*p**2*(1+p*(6-8*q)))
for name,(z,target) in res.items():
    if z['M']%2: print(name,'odd M',z['M'])
    zz=finish(z)
    ser,P,R,L=evaluate(zz,order=5-zz['P'] if False else 4)
    t=sp.expand(sp.series(target/p**zz['P'],p,0,4).removeO())
    # keep relative precision needed: mod p^4 total -> relative p^(4-P)
    prec=4-zz['P']
    diff=sp.expand(sp.series(ser-t,p,0,prec).removeO())
    print(name,'v=',zz['P'],'R=',sp.factor(R.subs(c4,1)),'(c4=1)','L=',L,'diff=',[sp.simplify(diff.subs(c4,s)) for s in (1,-1)])
