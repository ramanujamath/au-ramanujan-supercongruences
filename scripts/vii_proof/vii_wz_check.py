#!/usr/bin/env python3
"""
Checks every step of the WZ reduction of Conjecture VII:

  sum_{n<p} (1/2)_n^5/n!^5 (20n^2+8n+1) (-1)^n/4^n == p^2 - (7/6) p^5 B_{p-3}  (mod p^6)

Pure Python 3 (fractions only).  Usage:  python3 vii_wz_check.py [pmax]
"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial

def primes(a, b):
    return [n for n in range(max(a, 2), b) if all(n % d for d in range(2, int(n**.5) + 1))]

_B = [Fr(1)]
def bern(j):
    while len(_B) <= j:
        m = len(_B); _B.append(-sum(Fr(comb(m + 1, k)) * _B[k] for k in range(m)) / (m + 1))
    return _B[j]

def euler(n):  # Euler numbers E_n (E_0=1, E_2=-1, ...)
    E = [1]
    for k in range(1, n + 1):
        E.append(0 if k % 2 else -sum(comb(k, i) * E[i] for i in range(0, k, 2)))
    return E[n]

def poch(a, n):
    r = Fr(1)
    for i in range(n): r *= a + i
    return r

def modp(x, p, e=0):
    """x / p^e reduced mod p (x must have valuation >= e)."""
    x = Fr(x); n, d = x.numerator, x.denominator
    M = p**(e + 1)
    return (n * pow(d, -1, M) % M) // p**e % p

h = Fr(1, 2)
def F(n, k):
    if k < 0 or k > n: return Fr(0)
    return (Fr(20*n*n - 12*n*k + 8*n - 2*k + 1) * (-1)**(n + k) * poch(h, n)**3 * poch(h, n + k)
            * poch(h, n - k) / (4**n * poch(Fr(1), n)**3 * poch(Fr(1), n - k)**2 * poch(h, k)**2))
def G(n, k):
    f = F(n, k)
    return f * 32 * n**3 / ((2*n + 2*k - 1) * (20*n*n - 12*n*k + 8*n - 2*k + 1)) if f else Fr(0)

def H(n): return sum(Fr(1, i) for i in range(1, n + 1))
def O(n): return sum(Fr(1, 2*i - 1) for i in range(1, n + 1))

def check(pmax):
    ok = all(F(n, k - 1) - F(n, k) == G(n + 1, k) - G(n, k) for n in range(10) for k in range(1, 9))
    print("WZ relation F(n,k-1)-F(n,k) = G(n+1,k)-G(n,k) on 10x8 grid:", ok)
    bad = []
    for p in primes(13, pmax):
        m = (p - 1) // 2
        B = modp(bern(p - 3), p); E = euler(p - 3) % p
        inv = lambda a, b: a * pow(b, -1, p) % p
        S = sum(F(n, 0) for n in range(p))
        corner = F(m, m); tail = sum(F(m + j, m) for j in range(1, m + 1)); wz = sum(G(p, k) for k in range(1, m + 1))
        tests = {
          "split S = corner + tail + WZ": S == corner + tail + wz,
          "corner closed form": corner == Fr(8 * factorial(2*p), 16**p * factorial(m)**4),
          "corner == p^2 - 1/2 p^5 B": modp(corner - p*p, p, 5) == inv(-B, 2),
          "WZ sum == -7/4 p^5 B": modp(wz, p, 5) == inv(-7 * B, 4),
          "tail == 13/12 p^5 B": modp(tail, p, 5) == inv(13 * B, 12),
          "total == p^2 - 7/6 p^5 B": modp(S - p*p, p, 5) == inv(-7 * B, 6),
          "B1": sum(modp(Fr(16**k, k * comb(2*k, k)**2), p) for k in range(1, m + 1)) % p == (-2 * E) % p,
          "B2": sum(modp(Fr(16**k, k*k * comb(2*k, k)**2), p) for k in range(1, m + 1)) % p == (-8 * E) % p,
          "B3": sum(modp(Fr(16**k, (2*k - 1) * comb(2*k, k)**2), p) for k in range(1, m + 1)) % p == (inv(7 * B, 4) - 3 * E) % p,
        }
        u = [Fr((-1)**j * (10*j - 3), j*j * (2*j - 1) * comb(2*j, j)) for j in range(1, m + 1)]
        v = [Fr((-1)**j * (14*j - 1), 2 * j**3 * (2*j - 1) * comb(2*j, j)) for j in range(1, m + 1)]
        d = [Fr(3, 2) * H(j - 1) - O(j) - Fr(2, 2*j - 1) for j in range(1, m + 1)]
        tests["C1 (mod p^2)"] = modp(sum(u), p, 1) == inv(7 * B, 3)
        tests["C2"] = modp(sum(v) + sum(a * b for a, b in zip(u, d)), p) == (2 * B) % p
        tests["tail expansion"] = all(
            (F(m + j, m) - Fr(p**4, 4) * (u[j-1] + p * v[j-1]) * (1 + p * d[j-1])) .numerator % p**6 == 0
            for j in range(1, m + 1))
        failed = [k for k, t in tests.items() if not t]
        if failed: bad.append((p, failed))
    print(f"all piece values and lemmas B1-B3, C1, C2 hold for 13 <= p < {pmax}:", not bad)
    for p, f in bad: print("  FAILED at", p, f)

if __name__ == "__main__":
    check(int(sys.argv[1]) if len(sys.argv) > 1 else 110)
