from engine import *
from fractions import Fraction as Fr
from math import prod
import III
from check3 import G
def numval(zz,pv,c4v):
    mv=(pv-1)//2
    R=sp.Rational(zz['R'].subs({p:pv,c4:c4v}))
    val=Fr(R.p,R.q)*Fr(pv)**zz['P']
    two=sp.expand(zz['two']).subs(p,pv); val*=Fr(2)**int(two)
    for a,e in zz['E'].items(): val*=prod((1+Fr(a*pv,i) for i in range(1,pv)),start=Fr(1))**e
    for a,e in zz['F'].items(): val*=prod((1+Fr(a*pv,i) for i in range(1,mv+1)),start=Fr(1))**e
    return val
for name,k in [('m+1',lambda pv:(pv+1)//2),('p',lambda pv:pv),('p+m+1',lambda pv:pv+(pv+1)//2),('2p',lambda pv:2*pv)]:
    z,_=III.res[name]; zz=finish(z)
    print(name,[G(pv,k(pv))/numval(zz,pv,(-1)**((pv-1)//2)) for pv in (11,13,17)])
