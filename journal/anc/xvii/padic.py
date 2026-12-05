"""Symbolic p-adic expansion of the closed terms of the XVII row and of Lambda_0."""
import sympy as sp
P,q,B,E,dE,c4=sp.symbols('p q B E dE c4')
PREC=4  # logs modulo p^4
def trunc(x,n):
    x=sp.expand(sp.series(sp.expand(x),P,0,n).removeO()); return x
def hval(eps):
    """classical values: H^{(r)}_b for b in {p-1, m, N} as polynomials in p (to needed precision)."""
    E2=E+P*dE
    return {('P1',1):-P**2*B/3, ('P1',2):sp.Rational(2,3)*P*B, ('P1',3):0,
            ('M',1):-2*q+P*q**2-sp.Rational(2,3)*P**2*q**3-sp.Rational(7,12)*P**2*B,
            ('M',2):sp.Rational(7,3)*P*B, ('M',3):-2*B,
            ('N',1):-3*q+sp.Rational(3,2)*P*q**2-P**2*q**3+c4*P*(E2-2*E)-sp.Rational(7,12)*P**2*B,
            ('N',2):c4*(8*E-4*E2)+sp.Rational(14,3)*P*B, ('N',3):-9*B}
def base_val(base,eps):
    return {'P1':P-1,'M':(P-1)/2,'N':(P-1)/4 if eps==1 else (P-3)/4}[base]
def H(base,shift,r,eps):
    """H^{(r)}_{base+shift} modulo p^{PREC-r}; base in P1,M,N,N3 (N3 = p-1-N)."""
    hv=hval(eps)
    if base=='N3':
        val=hv[('P1',r)]
        for s in range(0,PREC-r):
            if r+s>3: break
            val-= (-1)**r*sp.binomial(r+s-1,s)*P**s*hv[('N',r+s)]
        b0=P-1-base_val('N',eps)
    else:
        val=hv[(base,r)]; b0=base_val(base,eps)
    if shift>0: val+=sum(1/(b0+i)**r for i in range(1,shift+1))
    if shift<0: val-=sum(1/(b0-i)**r for i in range(0,-shift))
    return trunc(val,PREC-r)
def logPr(base,shift,c,eps,power=1):
    return power*sum((-1)**(r+1)*sp.Integer(c)**r*P**r*H(base,shift,r,eps)/r for r in range(1,PREC))
def logE(j,eps): return logPr('P1',0,j,eps)
def expS(L,n): # exp of L (L = O(p)) truncated mod p^n
    s=0; t=1
    for i in range(n):
        s+=t; t=trunc(t*L/(i+1),n)
    return trunc(s,n)
