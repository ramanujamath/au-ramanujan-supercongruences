import sympy as sp
from fractions import Fraction as Fr
from math import comb
n=sp.symbols('n')
H1,H2,H3,H4,A2,A3,N,sg=sp.symbols('H1 H2 H3 H4 A2 A3 N sg')
def S1(E):
    m=n+1
    return E.subs({n:m,H1:H1+1/m,H2:H2+1/m**2,H3:H3+1/m**3,H4:H4+1/m**4,
                   A2:A2-sg/m**2,A3:A3-sg/m**3,N:N-sg*(H1+1/m)/m**2,sg:-sg},simultaneous=True)
def S(E,i):
    for _ in range(i): E=S1(E)
    return E
# numeric evaluators
def Hn(x,r=1): return sum(Fr(1,i**r) for i in range(1,x+1))
def An(x,r): return sum(Fr((-1)**i,i**r) for i in range(1,x+1))
def Nn(x): return sum(Fr((-1)**i,i*i)*Hn(i) for i in range(1,x+1))
def ev(E,x):
    vals={n:x,H1:Hn(x),H2:Hn(x,2),H3:Hn(x,3),H4:Hn(x,4),A2:An(x,2),A3:An(x,3),N:Nn(x),sg:(-1)**x}
    return sp.Rational(sp.nsimplify(E.subs({s:sp.Rational(v.numerator,v.denominator) if isinstance(v,Fr) else v for s,v in vals.items()})))
