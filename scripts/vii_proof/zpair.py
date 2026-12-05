from fractions import Fraction as Fr
import sympy as sp
def poch(a,n):
    r=Fr(1)
    if n<0:  # (a)_n = 1/(a+n)_{-n}
        return 1/poch(a+n,-n)
    for i in range(n): r*=a+i
    return r
h=Fr(1,2)
def Fz(n,k):
    if k>n or k<0: return Fr(0)
    return Fr(20*n*n-12*n*k+8*n-2*k+1)*(-1)**(n+k)*poch(h,n)**3*poch(h,n+k)*poch(h,n-k)/(Fr(4)**n*poch(Fr(1),n)**3*poch(Fr(1),n-k)**2*poch(h,k)**2)
# G from telescoping: F(n,k-1)-F(n,k) = G(n+1,k)-G(n,k), G(0,k)=0
def Gz(n,k):
    return sum(Fz(m,k-1)-Fz(m,k) for m in range(n))
# fit R(n,k)=G(n,k)/F(n-1,k)?? try ratio G(n,k)/F(n,k) for n>=k
n,k=sp.symbols('n k')
pts={}
for kk in range(1,5):
    xs=list(range(kk+1,kk+12)); ys=[sp.Rational(*(lambda q:(q.numerator,q.denominator))(Gz(x,kk)/Fz(x,kk))) for x in xs]
    pts[kk]=sp.factor(sp.interpolate(list(zip(xs,ys)),n)) if False else sp.factor(sp.rational_interpolate(list(zip(xs,ys)),4,X=n))
    print(kk,pts[kk])
