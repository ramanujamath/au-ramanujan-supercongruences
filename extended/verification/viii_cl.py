from engine import *
def C(top,bot,rest):  # binomial top!/(bot! rest!) each given as fact args
    z=fact(*top); z=mul(z,fact(*bot),-1); z=mul(z,fact(*rest),-1); return z
res={}
# corner k=m
z=num(512*c4); z['P']+=3; z=mul(z,num(3*p),-1)
z=mul(z,C((0,'P',0),(0,'m',0),(0,'m',0)),3)            # C(p-1,m)^3
z=mul(z,C((2,'r',0),(1,'r',0),(1,'r',0)),4)            # C(2p,p)^4
z=mul(z,C((3,'r',1),(1,'m',1),(1,'m',1)))              # C(3p+1,p+m+1)
z=mul(z,C((2,'r',0),(0,'m',0),(1,'m',1)),-1)           # C(2p,m)
z=mul(z,C((1,'m',0),(1,'r',0),(0,'m',0)),-2)           # C(p+m,p)
z['two']-=16*p+4*m
res['corner']=(z,p**2/4/(1+p*q)**6+sp.Rational(17,24)*p**5*B,6)
z=num(512); z['P']+=3; z=mul(z,num(4*p-1),-1)
z=mul(z,C((2,'r',0),(1,'r',0),(1,'r',0)),4)
z=mul(z,C((4,'r',0),(2,'r',0),(2,'r',0)))
z['two']-=16*p
res['edge']=(z,-sp.Rational(3,4)*p**3/(1+p*q)**16*(1+4*p+16*p**2),6)
for n,(z,t,mod) in res.items():
    zz=finish(z)
    two=sp.expand(zz['two']); al=sp.Poly(two,p).coeff_monomial(p); be=two.subs(p,1)
    R=sp.factor(sp.simplify(zz['R']*sp.Integer(2)**be*p**zz['P']))
    print(n,'coef:',[sp.factor(R.subs(c4,s)) for s in (1,-1)],'(1+pq)^',al,'E',{a:b for a,b in zz['E'].items() if b},'F',{a:b for a,b in zz['F'].items() if b})
    L,c2=logs(zz)
    full=sp.expand(sp.series(R*sp.exp(L+al*0),p,0,mod+1).removeO())  # al handled inside logs
    # logs() already adds al*log(1+pq); R includes 2^be
    for s in (1,-1):
        d=sp.expand(sp.series((R*sp.exp(L)-t).subs(c4,s),p,0,mod).removeO())
        print('   c4=',s,'diff mod p^%d:'%mod,d)
