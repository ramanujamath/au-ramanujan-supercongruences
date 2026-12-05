from padic import *
def logW(case):
    if case=='A':   # p=1 mod 4, k=N, u=0, K=p-1
        e=1; L=5*logE(1,e)+2*logPr('P1',0,2,e)+2*sp.log(1+P)+2*logPr('N',0,-1,e)+2*logPr('M',-1,-1,e) \
          -2*logPr('N',0,1,e)-2*logPr('M',0,1,e)-2*logPr('P1',-1,-1,e)
    if case=='B':   # p=1, k=p-1-N, u=2, n=p-3, j=m-1
        e=1; L=3*logE(1,e)+2*logE(2,e)+2*logE(3,e)+2*logPr('P1',-2,4,e)+2*logPr('N3',0,-1,e) \
          -2*logPr('M',-1,2,e)-2*logPr('N3',0,1,e)
    if case=='C':   # p=3, k=N, u=0, K=p-3
        e=3; L=5*logE(1,e)+2*logPr('P1',-2,2,e)+2*sp.log((1+P)*(1+P/2)*(1+P/3))+2*logPr('N',0,-1,e)+2*logPr('M',-2,-1,e) \
          -2*logPr('N',0,1,e)-2*logPr('M',-1,1,e)-2*logPr('P1',-3,-1,e)
    if case=='D':   # p=3, k=p-1-N, u=2, n=p-1, j=m
        e=3; L=3*logE(1,e)+2*logE(2,e)+2*logE(3,e)+2*logPr('P1',0,4,e)+2*logPr('N3',0,-1,e) \
          -2*logPr('M',0,2,e)-2*logPr('N3',0,1,e)
    return trunc(L,PREC)
def term(case):
    """8192*Fhat(p,k) for the special k, modulo p^7."""
    eps={'A':1,'B':1,'C':3,'D':3}[case]
    kk={'A':(P-1)/4,'B':(3*P-3)/4,'C':(P-3)/4,'D':(3*P-1)/4}[case]
    Q={'A':sp.Rational(1,16),'B':sp.Rational(9,16),'C':sp.Rational(1,16),'D':sp.Rational(9,16)}[case]
    Dred={'A':(2-P)**2,'B':(P-2)**2,'C':(P+2)**2,'D':(P+2)**2}[case]   # D_k/p^2
    W=expS(logW(case),PREC)
    U=trunc(Q*(1-2*P)*expS(-20*(P*q-P**2*q**2/2+P**3*q**3/3),PREC)*W,PREC)
    val=trunc(-16*(2*kk+1)*U/Dred,PREC)   # times p^3
    return val
