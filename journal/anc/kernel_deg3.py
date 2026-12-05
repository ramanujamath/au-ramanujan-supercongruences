"""Proof of the degree-three kernel identities of Proposition 4.4 (journal version).
Every step below is an exact symbolic identity checked with SymPy; see Appendix A.

Notation: S=(-1)^n, H=H_n, H2=H_n^(2), H3=H_n^(3), h2=hat H_n^(2), h3=hat H_n^(3),
N=sum_{i<=n}(-1)^i H_i/i^2,  M=sum_{i<=n} H_i/i^2.
"""
import sympy as sp
from fractions import Fraction as Fr
from math import comb
n,S,H,H2,H3,h2,h3,N,M=sp.symbols('n S H H2 H3 h2 h3 N M')
def up(e):   # value at n+1 in terms of values at n
    return e.subs({H:H+1/(n+1),H2:H2+1/(n+1)**2,H3:H3+1/(n+1)**3,h2:h2-S/(n+1)**2,h3:h3-S/(n+1)**3,
                   N:N-S*(H+1/(n+1))/(n+1)**2,M:M+(H+1/(n+1))/(n+1)**2,S:-S,n:n+1},simultaneous=True)
def zero(e):
    e=sp.expand(sp.numer(sp.together(e)))
    e=sp.expand(e.subs(S**2,1)); e=sp.expand(e.subs(S**3,S)); e=sp.expand(e.subs(S**2,1))
    return e==0
# closed forms
C=dict(
 V=(S-1)/(n+1), U=H2+2*h2,
 Y=(n+1)/(n+2)*((-S-1)/(n+2)+S/(n+1)+S*H),
 W=1/(n+1)**2-S/(n+1)**2+S*H/(n+1)+H2+2*h2,
 W3=1/(n+1)**2-S/(n+1)**2-H/(n+1),
 T1=-H*H2-H3-2*H*h2-2*h3+4*N+M, T3=H*H2-2*H3+2*H*h2-h3-2*N, U3=-H*H2-2*H*h2+h3+2*N+M,
 P1=-1/n, P2=-H/n, P3=(H-2/n)/n,
 B0=-H2, B1=-H*H2-H3+M, B2b=-M, B3=M-2*H3)
C['Y3']=S*C['Y']-H
# recursions X(n+1)-X(n) = R, R written at level n (quantities at n+1 via up())
R=dict(
 W =-C['Y']/(n+1)+(-S)*(H+1/(n+1))/(n+1),
 W3=-C['Y3']/(n+1)+C['V']/(n+1),
 T1=-C['W']/(n+1)+(-S)*(H+1/(n+1))/(n+1)**2,
 T3=-C['W3']/(n+1)+C['U']/(n+1),
 U3=-C['U']/(n+1)+(-S)/(n+1)**3,
 U =-C['V']/(n+1)+(-S)/(n+1)**2,
 B0=up(C['P1'])/(n+1), B1=up(C['B0'])/(n+1), B2b=up(C['P2'])/(n+1), B3=up(C['P3'])/(n+1))
ok=True
for X,r in R.items():
    res=zero(up(C[X])-C[X]-r); ok&=res; print('recursion',X,res)
# base values n=1 (exact)
def Hs(m,r=1): return sum(Fr(1,i**r) for i in range(1,m+1))
def num(m):
    u=lambda c: Fr((-1)**c,c*c*comb(m,c))
    return dict(V=sum(Fr((-1)**c,c*comb(m,c)) for c in range(1,m+1)),U=sum(u(c) for c in range(1,m+1)),
      Y=sum(Fr((-1)**c,comb(m,c))*Hs(c) for c in range(1,m+1)),Y3=sum(Fr((-1)**c,comb(m,c))*Hs(m-c) for c in range(1,m+1)),
      W=sum(Fr((-1)**c,c*comb(m,c))*Hs(c) for c in range(1,m+1)),W3=sum(Fr((-1)**c,c*comb(m,c))*Hs(m-c) for c in range(1,m+1)),
      T1=sum(u(c)*Hs(c) for c in range(1,m+1)),T3=sum(u(c)*Hs(m-c) for c in range(1,m+1)),U3=sum(u(c)/c for c in range(1,m+1)),
      P1=sum((-1)**k*comb(m,k)*Hs(k) for k in range(1,m+1)),P2=sum((-1)**k*comb(m,k)*Hs(k,2) for k in range(1,m+1)),
      P3=sum((-1)**k*comb(m,k)*Hs(k)**2 for k in range(1,m+1)),
      B0=sum(Fr((-1)**k*comb(m,k),k)*Hs(k) for k in range(1,m+1)),B1=sum(Fr((-1)**k*comb(m,k),k*k)*Hs(k) for k in range(1,m+1)),
      B2b=sum(Fr((-1)**k*comb(m,k),k)*Hs(k,2) for k in range(1,m+1)),B3=sum(Fr((-1)**k*comb(m,k),k)*Hs(k)**2 for k in range(1,m+1)))
v1=num(1); sub1={n:1,S:-1,H:1,H2:1,H3:1,h2:-1,h3:-1,N:-1,M:1}
for X in C:
    b=sp.nsimplify(C[X].subs(sub1))==sp.Rational(v1[X].numerator,v1[X].denominator); ok&=b
    if not b: print('base fails',X)
print('base n=1 all:',ok)
# assembly (Section A.3): kernel sums
KH2k=-2*H3; KHk=2*h2; Kk1=-2*H; Kk2=-2*H**2
S1=C['B1']-H*H2+H*C['U']-C['T1']
S2p=(C['B3']+C['B2b'])+2*(C['T1']-C['U3']-C['T3'])+2*H*C['U']
S3p=C['B3']-2*C['T3']+2*(C['T1']-C['U3'])+H*C['U']-C['U3']
tgt=dict(Hk_k2=4*H*h2+2*h3-4*N, Hk2_k=2*H3-4*h3+8*N, HkHnk_k=2*H*h2-5*h3+6*N)
a1=zero(S1-tgt['Hk_k2']); a2=zero(S2p-KH2k-tgt['Hk2_k']); a3=zero(S3p+H*KHk-tgt['HkHnk_k'])
print('assembly H_k/k^2',a1,' H_k^2/k',a2,' H_kH_{n+k}/k',a3); ok&=a1&a2&a3
# Pfaff-Saalschutz relations
a,eps=sp.symbols('a eps'); Hr=sp.symbols('Hr1:8')
def sumpow(r,order):  # sum_{j<=n} 1/(j-eps)^r up to eps^order
    return sum(sp.binomial(r+t-1,t)*eps**t*Hr[r+t-1] for t in range(order+1))
logR=0
for r in range(1,4):
    logR+= -a**r/r*sumpow(r,3) - (-1)**(r+1)*a**r/r*Hr[r-1]
Rser=sp.expand(sp.series(sp.exp(logR),a,0,3).removeO())
Rser=sp.expand(sp.series(Rser,eps,0,3).removeO())
R21=Rser.coeff(a,2).coeff(eps,1); R12=Rser.coeff(a,1).coeff(eps,2)
hsub={Hr[0]:H,Hr[1]:H2,Hr[2]:H3}
R21=R21.subs(hsub); R12=R12.subs(hsub)
# [a^2 eps]: -sum K u/k^2 = R21, u=H_k-H_{n+k}+H_n
A4=S1+H*Kk2+R21
# [a eps^2]: sum K (u^2+v)/(2k) = R12
KHnk=-2*H**2+H2+2*h2
A3=2*R12-S2p+2*S3p+2*H*KHnk-(H**2+H2)*Kk1
tA4=-2*H**3+2*H*H2-H3+4*H*h2+2*h3-4*N
tA3=-2*H**3+4*H*H2-2*H3+4*H*h2-6*h3+4*N
b4=zero(A4-tA4); b3=zero(A3-tA3); print('Saalschutz A4',b4,' A3',b3); ok&=b4&b3
print('ALL CHECKS PASSED' if ok else 'FAILURE')
