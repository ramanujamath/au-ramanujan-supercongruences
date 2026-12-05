#!/usr/bin/env python3
"""
Verification for Theorem 8.12:  Lambda_1 == lambda_p (mod p), which with Proposition 8.8
gives Theorem 8.1 (Au's conjecture for Series XVII mod p^7).

Part A (exact, symbolic; this is the computer-checkable algebra of the proof):
  for each class eps = p mod 4, build
    - the coefficient vector a_{cs} and the depth-one remainder R_eps of Lemma 8.10,
    - the relations of Proposition 8.11 (stuffle, reflection, a+b+c=p),
  check that the stated multipliers give  sum lambda_i rel_i = a.T12 - D_eps  with no double
  sums left, and that substituting the depth-one values of Lemma 8.5 gives exactly 128*lambda_p.
Part B (numerical checks of Corollary 8.3, Lemmas 8.9-8.10, Proposition 8.11, Lemma 8.5 for primes 7 <= p < PMAX).

Usage:  python3 verify_lambda1.py [PMAX]     (needs sympy)
"""
import sys, itertools
import sympy as sp
from fractions import Fraction as Fr
from sympy import primerange, bernoulli, euler

q = sp.Symbol('q'); Bs, Es = sp.symbols('B E')
Z1 = [sp.Symbol('Z1_%d' % c) for c in range(4)]
Z2 = [sp.Symbol('Z2_%d' % c) for c in range(4)]
Z3 = [sp.Symbol('Z3_%d' % c) for c in range(4)]
T12 = {(c, s): sp.Symbol('T12_%d%d' % (c, s)) for c in range(4) for s in range(4)}
T21 = {(c, s): sp.Symbol('T21_%d%d' % (c, s)) for c in range(4) for s in range(4)}
TV = list(T12.values()) + list(T21.values())

# ---------------- Lemma 8.10 data ----------------
def Q16(rho, eps):            # 16*Q_k for x = <4k> in class rho mod 4
    return [1, 9, 9, 225][(-eps * rho) % 4]
def gam(rho, c):               # gamma(rho, c)
    return 8 - 8 * ((c - rho) % 2 == 0) - 16 * (c == rho)
def Csym(rho, eps):
    u = (-eps * rho) % 4
    return -2 - 20*q - 8*(rho % 2)*(Z1[0] + Z1[2]) - 16*sum(Z1[(-w*eps) % 4] for w in range(u))
def inner(rho, eps, Pc):
    return Csym(rho, eps) + sum(gam(rho, c) * Pc[c] for c in range(4))
def Psmall(e):
    return [sum(sp.Rational(1, n) for n in range(1, e) if n % 4 == c) for c in range(4)]
def Pnear(d, eps):             # sum_{n<p-d, n=c} 1/n  mod p
    return [Z1[c] - sum(sp.Rational(-1, j) for j in range(1, d+1) if (eps-j) % 4 == c) for c in range(4)]
def lemma2(eps):
    a = {(c, s): Q16((s-1) % 4, eps)*gam((s-1) % 4, c) - Q16((s+1) % 4, eps)*gam((s+1) % 4, c)
         for c in range(4) for s in range(4)}
    R = sum((Q16((s-1) % 4, eps)*Csym((s-1) % 4, eps) - Q16((s+1) % 4, eps)*Csym((s+1) % 4, eps))*Z2[s]
            for s in range(4))
    R -= Q16(0, eps)*inner(0, eps, Psmall(1))                       # e = 1, first sum
    for d in (2, 1):                                                  # e = p-2, p-1, first sum
        r = (eps-d-1) % 4; R -= Q16(r, eps)*inner(r, eps, Pnear(d, eps))/sp.Integer(d)**2
    for e in (1, 2, 3):                                               # e = 1,2,3, second sum
        r = (e-3) % 4; R += Q16(r, eps)*inner(r, eps, Psmall(e))/sp.Integer(e)**2
    L = 0                                                             # the line -8/(e-2)
    for s in range(4):
        w = Q16((s-3) % 4, eps); t = (s-2) % 4
        S1e = Z1[s] - sum(sp.Rational(1, e) for e in (1, 2, 3) if e % 4 == s)
        S2e = Z2[s] - sum(sp.Rational(1, e**2) for e in (1, 2, 3) if e % 4 == s)
        S1d = Z1[t] - (1 if t == 1 else 0) - sum(sp.Rational(-1, j) for j in (1, 2) if (eps-j) % 4 == t)
        L += w*(sp.Rational(1, 4)*S1d - sp.Rational(1, 4)*S1e - sp.Rational(1, 2)*S2e)
    return a, sp.expand(R + 8*L)

# ---------------- Proposition 8.11 relations ----------------
def stuffle(c, s, eps):  return T12[c, s] + T21[s, c] - Z1[c]*Z2[s] + (Z3[c] if c == s else 0)
def reflect(c, s, eps):  return T12[c, s] + T21[(eps-s) % 4, (eps-c) % 4]
def X(r, eps):           return T21[r[2], (eps-r[0]) % 4] + T21[r[2], (eps-r[1]) % 4]
def sum1p(r, rp, eps):   return X(r, eps) - X(rp, eps)

MULT = {  # (relation, args) : multiplier, from the proof
 1: [('st',(0,0),1792),('re',(0,0),-3520),('st',(0,1),1792),('re',(0,1),-1808),('re',(0,2),1728),
     ('st',(0,3),-3584),('re',(0,3),3600),('st',(1,0),3600),('st',(1,1),-64),('st',(1,2),-3600),
     ('st',(1,3),64),('st',(2,0),-1792),('re',(2,0),64),('st',(2,1),1792),('re',(2,1),-1648),
     ('re',(2,2),1728),('re',(2,3),-144),('st',(3,0),-144),('st',(3,1),-64),('st',(3,2),144),
     ('st',(3,3),64),('s1',((0,0,1),(0,1,0)),1792),('s1',((0,2,3),(2,3,0)),-1792),
     ('s1',((1,1,3),(1,3,1)),1792)],
 3: [('st',(0,0),-1792),('re',(0,0),3520),('st',(0,1),3584),('re',(0,1),-3600),('re',(0,2),-1728),
     ('st',(0,3),-1792),('re',(0,3),1808),('st',(1,0),1792),('re',(1,0),-1648),('st',(1,1),-1792),
     ('re',(1,1),1728),('re',(1,2),-144),('re',(1,3),64),('st',(2,0),1728),('st',(2,1),144),
     ('st',(2,2),-1728),('st',(2,3),-144),('st',(3,0),-3600),('st',(3,1),-64),('st',(3,2),3600),
     ('st',(3,3),64),('s1',((0,0,3),(0,3,0)),-1792),('s1',((0,1,2),(0,2,1)),-1792),
     ('s1',((0,1,2),(1,2,0)),1792),('s1',((1,3,3),(3,3,1)),1792)]}
def rel(kind, args, eps):
    return {'st': lambda: stuffle(*args, eps), 're': lambda: reflect(*args, eps),
            's1': lambda: sum1p(*args, eps)}[kind]()

# ---------------- Lemma 8.5 values ----------------
def depth_one(eps):
    c4 = 1 if eps == 1 else -1
    z1 = {0: -sp.Rational(3, 4)*q, 2: -sp.Rational(1, 4)*q}; z1[eps] = sp.Rational(3, 4)*q; z1[(eps-2) % 4] = sp.Rational(1, 4)*q
    z2 = {0: c4*Es/4, 2: -c4*Es/4}; z2[eps] = c4*Es/4; z2[(eps-2) % 4] = -c4*Es/4
    z3 = {0: -sp.Rational(9, 64)*Bs, 2: -sp.Rational(7, 64)*Bs}; z3[eps] = sp.Rational(9, 64)*Bs; z3[(eps-2) % 4] = sp.Rational(7, 64)*Bs
    return c4, z1, z2, z3

def part_A():
    ok = True
    for eps in (1, 3):
        a, R = lemma2(eps)
        comb = sp.expand(sum(m*rel(k, args, eps) for k, args, m in MULT[eps]))
        aT = sum(a[c, s]*T12[c, s] for c in range(4) for s in range(4))
        D = sp.expand(comb - aT)                       # comb == 0 mod p, so a.T12 == -D
        no_double = all(D.coeff(t) == 0 for t in TV)
        total = sp.expand(R - D)                       # == 128 Lambda_1 (mod p)
        c4, z1, z2, z3 = depth_one(eps)
        sub = {**{Z1[c]: z1[c] for c in range(4)}, **{Z2[c]: z2[c] for c in range(4)}, **{Z3[c]: z3[c] for c in range(4)}}
        lam1 = sp.expand(total.subs(sub)/128)
        lamp = sp.Rational(809, 576) - sp.Rational(5, 4)*c4 + sp.Rational(5, 36)*q + sp.Rational(13, 8)*c4*q + sp.Rational(127, 64)*c4*Bs
        good = no_double and sp.expand(lam1 - lamp) == 0
        print(f"[A] p = {eps} mod 4: double sums eliminated: {no_double};  Lambda_1 = {lam1};  equals lambda_p: {good}")
        ok &= good
    return ok

# ---------------- Part B: numerical checks ----------------
def md(x, p): x = Fr(x); return x.numerator * pow(x.denominator, -1, p) % p
def numeric(p):
    inv = lambda t: pow(t % p, -1, p); m = (p-1)//2; eps = p % 4
    H = [0]*(4*p+1)
    for i in range(1, 4*p+1): H[i] = (H[i-1] + (inv(i) if i % p else 0)) % p
    qq = md(Fr(pow(2, p-1)-1, p), p)
    # Lambda_1 from the definition (journal, Section 8) and Lemma 1
    L = 0; ok1 = True
    for k in range(1, p):
        if (4*k+1) % p == 0 or (4*k+3) % p == 0 or k == m: continue
        Qk = Fr(1, 16) if 4*k < p else (Fr(9, 16) if 4*k < 3*p else Fr(225, 16))
        w = md(Qk, p)*(2*k+1)*inv((4*k+1)**2*(4*k+3)**2) % p
        if 2*k < p: A1 = (-2-2*inv(k)-20*qq+2*(2*H[4*k]+2*H[4*k-1]-H[2*k-1]-H[2*k]-H[k-1]-H[k])) % p
        else:
            j = 2*k-p; A1 = (-2-2*inv(k)-20*qq+2*(4*H[2*j]-2*H[j]-H[k-1]-H[k])) % p
        ok1 &= A1 == (-2-20*qq+8*H[4*k % p]-4*H[2*k % p]-4*H[k]) % p
        L = (L + w*A1) % p
    # colored sums
    Zn = {(j, c): sum(inv(n)**j for n in range(1, p) if n % 4 == c) % p for j in (1, 2, 3) for c in range(4)}
    t12 = {k_: 0 for k_ in T12}; t21 = {k_: 0 for k_ in T21}; p1 = [0]*4; p2 = [0]*4
    for e in range(1, p):
        s = e % 4
        for c in range(4):
            t12[c, s] = (t12[c, s] + p1[c]*inv(e)**2) % p; t21[c, s] = (t21[c, s] + p2[c]*inv(e)) % p
        p1[s] = (p1[s] + inv(e)) % p; p2[s] = (p2[s] + inv(e)**2) % p
    sub = {q: qq}
    for c in range(4):
        sub[Z1[c]] = Zn[1, c]; sub[Z2[c]] = Zn[2, c]; sub[Z3[c]] = Zn[3, c]
        for s in range(4): sub[T12[c, s]] = t12[c, s]; sub[T21[c, s]] = t21[c, s]
    ev = lambda x: md(Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)), p)
    a, R = lemma2(eps)
    ok2 = (sum(a[c, s]*t12[c, s] for c in range(4) for s in range(4)) + ev(R.subs(sub))) % p == 128*L % p
    rels = [stuffle(c, s, eps) for c in range(4) for s in range(4)] + [reflect(c, s, eps) for c in range(4) for s in range(4)]
    for r1, r2 in itertools.product(range(4), repeat=2):
        r = (r1, r2, (eps-r1-r2) % 4)
        rels += [sum1p(r, rp, eps) for rp in itertools.permutations(r)]
    ok3 = all(ev(x.subs(sub)) == 0 for x in rels)
    c4, z1, z2, z3 = depth_one(eps)
    Bv = md(Fr(bernoulli(p-3).p, bernoulli(p-3).q), p); Ev = int(euler(p-3)) % p
    s4 = {q: qq, Bs: Bv, Es: Ev}
    ok4 = all(ev(zz[c].subs(s4)) == Zn[j, c] for j, zz in ((1, z1), (2, z2), (3, z3)) for c in range(4))
    lamp = (md(Fr(809, 576), p) - md(Fr(5, 4), p)*c4 + md(Fr(5, 36), p)*qq + md(Fr(13, 8), p)*c4*qq + md(Fr(127, 64), p)*c4*Bv) % p
    return ok1, ok2, ok3, ok4, L == lamp

if __name__ == "__main__":
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    okA = part_A()
    bad = [p for p in primerange(7, pmax) if not all(numeric(p))]
    print(f"[B] Corollary 8.3, Lemmas 8.5, 8.9-8.10, Prop. 8.11 and Lambda_1 == lambda_p checked numerically for 7 <= p < {pmax}; failures: {bad}")
    print("ALL CHECKS PASSED" if okA and not bad else "SOME CHECK FAILED")
