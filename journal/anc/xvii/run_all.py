#!/usr/bin/env python3
"""
Series XVII (Section 8): every computation behind Theorem 8.1 (Au's conjecture mod p^7).

 [1] exact identities (Fractions), all 1 <= k < p, 7 <= p < PMAX:
     single-row identity S(p) = 8192 sum_k Fhat(p,k); the factorial form of Fhat(p,k);
     the four-regime product formula of Lemma 8.2 for U_k; the closed form of 8192 Fhat(p,0).
 [2] symbolic p-adic expansions (SymPy): the special terms modulo p^7 (Lemma 8.6),
     Lambda_0 modulo p^2 (Lemma 8.7), and the assembly of Proposition 8.8.
 [3] numerical checks of Lemma 8.4 (H_{[p/4]} mod p^3), Lemma 8.5 (Z_2 mod p^2) and Lemma 8.7.
 [4] Lambda_1 == lambda_p (Theorem 8.12): exact elimination algebra, see lambda1.py.

Usage:  python3 run_all.py [PMAX]      (needs sympy; PMAX defaults to 60)
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import factorial
from sympy import primerange, bernoulli, euler
import sympy as sp
from row import Fhat, tn, vp, Ej, U, W
from padic import P, q, B, E, dE, c4, hval
from special_terms import term, logW
from lambda0 import Lambda0, Zvals, F0

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 60
ok_all = True
# [1]
ok = True
for p in primerange(7, PMAX):
    qq = Fr(pow(2, p-1)-1, p)
    ok &= sum(tn(n) for n in range(p)) == 8192*sum(Fhat(p, k) for k in range(p))
    for k in range(1, p):
        Q = [Fr(1, 16), Fr(9, 16), Fr(9, 16), Fr(225, 16)][4*k//p]
        ok &= U(p, k) == Q*(1-2*p)*(1+p*qq)**-20*W(p, k)
        Pk = Fr(1)
        for j in range(1, 2*p, 2): Pk *= j*j-16*k*k
        ok &= Fhat(p, k) == (2*k+1)*p**3*(2*p-1)*factorial(2*p)**3*Pk**2/(Fr((4*k+1-2*p)**2*(4*k+3-2*p)**2)*Fr(2)**(16*p)*factorial(p)**6*factorial(p-k-1)**2*factorial(p+k)**2)
    ok &= 8192*Fhat(p, 0) == -p**5*Ej(1, p)**7/((1+p*qq)**20*(1-2*p)*(3-2*p)**2)
print(f"[1] exact identities for 7 <= p < {PMAX}: {ok}"); ok_all &= ok
# [2]
lam_p = lambda cc: sp.Rational(809, 576)-sp.Rational(5, 4)*cc+sp.Rational(5, 36)*q+sp.Rational(13, 8)*cc*q+sp.Rational(127, 64)*cc*B
L1 = sp.Symbol('Lambda1')
for eps, cases in ((1, 'AB'), (3, 'CD')):
    cc = 1 if eps == 1 else -1
    for c in cases:
        print(f"[2] p={eps} mod 4, special term {c}: 8192 Fhat / p^3 ==", sp.collect(sp.expand(term(c).subs(c4, cc)), P))
    L0 = Lambda0(eps).subs(c4, cc)
    print(f"[2] p={eps} mod 4: Lambda_0 ==", sp.collect(L0, P), "(mod p^2)")
    S = sp.expand(P**3*sum(term(c) for c in cases).subs(c4, cc)+P**5*F0()-9*P**6-16*P**5*(L0+P*L1))
    S = sp.expand(sp.series(S, P, 0, 7).removeO())
    good = sp.expand(S-(cc*P**3-16*P**6*(L1-lam_p(cc)))) == 0
    print(f"[2] p={eps} mod 4: S(p) == c4 p^3 - 16 p^6 (Lambda_1 - lambda_p) (mod p^7): {good}"); ok_all &= good
# [3]
def ev(expr, p):
    qq = Fr(pow(2, p-1)-1, p); b = bernoulli(p-3); Bv = Fr(int(b.p), int(b.q)); Ev = int(euler(p-3))
    dEv = Fr(int(euler(2*p-4))-Ev, p); cc = 1 if p % 4 == 1 else -1
    v = sp.Rational(sp.expand(expr).subs({P: p, q: sp.Rational(qq.numerator, qq.denominator), B: sp.Rational(Bv.numerator, Bv.denominator),
                                          E: Ev, dE: sp.Rational(dEv.numerator, dEv.denominator), c4: cc}))
    return Fr(int(v.p), int(v.q))
ok = True
for p in primerange(11, PMAX):
    eps = p % 4; m = (p-1)//2; N = p//4; spec = [N, p-1-N]
    L0 = sum([Fr(1, 16), Fr(9, 16), Fr(9, 16), Fr(225, 16)][4*k//p]*(2*k+1)/Fr((4*k+1-2*p)**2*(4*k+3-2*p)**2)
             for k in range(1, p) if k != m and k not in spec)
    ok &= vp(L0-ev(Lambda0(eps), p), p) >= 2
    ok &= vp(sum(Fr(1, i) for i in range(1, N+1))-ev(hval(eps)[('N', 1)], p), p) >= 3
    ok &= vp(sum(Fr(1, i**3) for i in range(1, N+1))-ev(hval(eps)[('N', 3)], p), p) >= 1
    Z = Zvals(eps)
    ok &= all(vp(sum(Fr(1, n**2) for n in range(1, p) if n % 4 == c)-ev(Z[2, c], p), p) >= 2 for c in range(4))
    ok &= all(vp(8192*Fhat(p, k)-p**3*ev(term(cs), p), p) >= 7 for k, cs in zip(spec, ('AB' if eps == 1 else 'CD')))
print(f"[3] Lemmas 8.4, 8.5, 8.6, 8.7 numerically for 11 <= p < {PMAX}: {ok}"); ok_all &= ok
# [4]
import lambda1
ok = lambda1.part_A() and not [p for p in primerange(7, min(PMAX, 200)) if not all(lambda1.numeric(p))]
print(f"[4] Lambda_1 == lambda_p: {ok}"); ok_all &= ok
print("ALL CHECKS PASSED" if ok_all else "SOME CHECK FAILED")
