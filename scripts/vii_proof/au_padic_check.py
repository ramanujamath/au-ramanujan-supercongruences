#!/usr/bin/env python3
"""
Numerical evidence for p-adic analogues (with L-value corrections) of the
classical Ramanujan-type 1/pi^k series behind Au, "q-analogues of WZ seeds and
Ramanujan 1/pi^k-formulas" (arXiv:2403.04555).

For each series  sum_n z^n prod_i (a_i)_n / n!^d * P(n)  we compute the
truncation  S(p) = sum_{n=0}^{p-1}  exactly mod p^N and test the law

    S(p) == a * chi(p) * p^k  +  c * p^(2k+1) * L(2+k-p, psi)   (mod p^(2k+2))

with c a fixed rational, fitted on 2/3 of the primes and checked on the rest.
L(1-m, psi) = -B_{m,psi}/m is computed from generalized Bernoulli numbers.

Pure Python 3, no dependencies.  Usage:  python3 au_padic_check.py [pmax]
"""
import sys
from fractions import Fraction as F
from math import comb

# ---------- number theory helpers ----------
def primes(a, b):
    return [n for n in range(max(a, 2), b) if all(n % d for d in range(2, int(n**.5) + 1))]

def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0

def kron(D, n):  # Kronecker symbol (D/n), n > 0
    r = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0: return 0
        r *= 1 if D % 8 in (1, 7) else -1
    return r * jacobi(D, n) if n > 1 else r

_B = [F(1)]
def bern(j):
    while len(_B) <= j:
        m = len(_B)
        _B.append(-sum(F(comb(m + 1, k)) * _B[k] for k in range(m)) / (m + 1))
    return _B[j]

def bern_poly(m, x):
    return sum(F(comb(m, j)) * bern(j) * x**(m - j) for j in range(m + 1))

def L_neg(D, p, s):
    """L(s - p, chi_D) mod p, for small s (i.e. L(1-m) with m = p - s + 1)."""
    m = p - s + 1
    if abs(D) == 1:
        v = -bern(m) / m
    else:
        f = abs(D)
        Bm = F(f)**(m - 1) * sum(kron(D, a) * bern_poly(m, F(a, f)) for a in range(1, f + 1))
        v = -Bm / m
    return v.numerator % p * pow(v.denominator % p, -1, p) % p

def crt(ms, rs):
    x, M = 0, 1
    for m, r in zip(ms, rs):
        x += M * ((r - x) * pow(M, -1, m) % m); M *= m
    return x % M, M

def ratrec(a, m):
    import math
    r0, r1, s0, s1 = m, a % m, 0, 1
    bound = math.isqrt(m // 2)
    while r1 > bound:
        q = r0 // r1; r0, r1 = r1, r0 - q * r1; s0, s1 = s1, s0 - q * s1
    return F(r1, s1) if s1 and abs(s1) <= bound else None

def trunc_sum(params, z, poly, p, M):
    """sum_{n<p} poly(n) z^n prod (a)_n / n!^len(params)  mod M."""
    s, t = 0, 1
    for n in range(p):
        s = (s + poly(n) * t) % M
        if n == p - 1: break
        num, den = z.numerator, z.denominator
        for a in params:
            num *= a.numerator + n * a.denominator
            den *= a.denominator * (n + 1)
        t = t * num % M * pow(den, -1, M) % M
    return s

# ---------- the series ----------
h = F(1, 2)
q4 = [h, F(1, 4), F(3, 4)]
SERIES = [
  # name, params, z, P(n), a, k (power of 1/pi), leading character D
  ("II/XI/XIX  (6n+1), 1/4",          [h]*3, F(1, 4),     lambda n: 6*n+1, 1, 1, -4),
  ("III/XII/XVIII/XXI (42n+5), 1/64", [h]*3, F(1, 64),    lambda n: 42*n+5, 5, 1, -4),
  ("IV  (6n+1), -1/8",                [h]*3, F(-1, 8),    lambda n: 6*n+1, 1, 1, -8),
  ("V/VI (20n+3), -1/4",              q4,    F(-1, 4),    lambda n: 20*n+3, 3, 1, -4),
  ("XVI (8n+1), 1/9",                 q4,    F(1, 9),     lambda n: 8*n+1, 1, 1, -3),
  ("X   (28n+3), -1/48",              q4,    F(-1, 48),   lambda n: 28*n+3, 3, 1, -3),
  ("I   (154n+15), -27/512",          [h, F(1, 6), F(5, 6)], F(-27, 512), lambda n: 154*n+15, 15, 1, -8),
  ("(1.1) 1103, 1/99^4 [control]",    q4,    F(1, 99**4), lambda n: 26390*n+1103, 1103, 1, -8),
  ("VII (20n^2+8n+1), -1/4",          [h]*5, F(-1, 4),    lambda n: 20*n*n+8*n+1, 1, 2, 1),
  ("VIII (820n^2+180n+13), -1/2^10",  [h]*5, F(-1, 1024), lambda n: 820*n*n+180*n+13, 13, 2, 1),
  ("IX/XV (120n^2+34n+3), 1/16",      [h]*3 + [F(1, 4), F(3, 4)], F(1, 16), lambda n: 120*n*n+34*n+3, 3, 2, 1),
  ("XVII 1/pi^3, 1/64",               [h]*7, F(1, 64),    lambda n: (6*n+1)*(28*n*n+8*n+1), 1, 3, -4),
  ("XIII Cullen 1/pi^4, 1/2^12",      [h]*7 + [F(1, 4), F(3, 4)], F(1, 4096),
        lambda n: 43680*n**4+20632*n**3+4340*n**2+466*n+21, 21, 4, 1),
  ("XIV Zhao 1/pi^4, -27/256",        [h]*5 + [F(1, 4), F(3, 4), F(1, 3), F(2, 3)], F(-27, 256),
        lambda n: 4528*n**4+3180*n**3+972*n**2+147*n+9, 9, 4, 1),
]
CORR_CHARS = [1, -4, -3, -8, 8, 12, 5]

def run(pmax):
    for name, pa, z, P, a, k, D in SERIES:
        e = 2*k + 1; M_exp = e + 1
        ps = [p for p in primes(13, pmax) if z.numerator % p and z.denominator % p]
        res, ok = {}, True
        for p in ps:
            M = p**M_exp
            d = (trunc_sum(pa, z, P, p, M) - a * kron(D, p) * p**k) % M
            if d % p**e: ok = False; break
            res[p] = (d // p**e) % p
        if not ok:
            print(f"{name}: FAILS mod p^{e} at p={p}"); continue
        fit = None
        for D2 in CORR_CHARS:
            # parity: L(2+k-p, psi) nonzero needs psi(-1) = (-1)^k
            if (1 if D2 > 0 else -1) != (-1)**k:
                continue
            qs = [p for p in ps if L_neg(D2, p, 2+k) != 0]
            cs = [res[p] * pow(L_neg(D2, p, 2+k), -1, p) % p for p in qs]
            cut = len(qs) * 2 // 3
            c, m = crt(qs[:cut], cs[:cut]); q = ratrec(c, m)
            if q and all(q.denominator % p and (q.numerator * pow(q.denominator, -1, p) - c2) % p == 0
                         for p, c2 in zip(qs[cut:], cs[cut:])):
                fit = (q, D2); break
        lead = f"{a}*({D}/p)*p^{k}" if D != 1 else f"{a}*p^{k}"
        if fit:
            print(f"{name}:  S == {lead} + ({fit[0]}) p^{e} L({2+k}-p, chi_{fit[1]})  mod p^{M_exp}"
                  f"   [{len(ps)} primes 13..{pmax}]")
        else:
            print(f"{name}:  S == {lead} mod p^{e}; no single-L fit at p^{e}")

if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 110)
