"""
Creative-telescoping certificates for kernel identities  A(n) = sum_{k=1}^n K(n,k) w(n,k) = C(n),
K(n,k) = (-1)^k binom(n,k) binom(n+k,k).
We look for G(n,k) = K(n,k) g(n,k), g a polynomial in harmonic symbols with rational coefficients,
such that   t(n+1,k) - t(n,k) = G(n,k+1) - G(n,k)   identically, where t = K w.
Harmonic numbers are formal symbols with shift rules; the identity is then a rational-function identity.
"""
import sympy as sp, random, itertools
n,k=sp.symbols('n k')
# formal symbols
Hk,H2k,Hnk,H2nk,H2k_,Hn,H2n,H3n,hn2,hn3,Nn,S=sp.symbols('Hk H2k Hnk H2nk H2kk Hn H2n H3n hn2 hn3 Nn S')
# Hk=H_k, H2k=H^{(2)}_k, Hnk=H_{n+k}, H2nk=H^{(2)}_{n+k}, H2k_ = H_{2k}
def shift_k(e):   # k -> k+1
    return e.subs({Hk:Hk+1/(k+1), H2k:H2k+1/(k+1)**2, Hnk:Hnk+1/(n+k+1), H2nk:H2nk+1/(n+k+1)**2,
                   H2k_:H2k_+1/(2*k+1)+1/(2*k+2), k:k+1},simultaneous=True)
def shift_n(e):   # n -> n+1 (k fixed)
    return e.subs({Hnk:Hnk+1/(n+k+1), H2nk:H2nk+1/(n+k+1)**2, Hn:Hn+1/(n+1), n:n+1},simultaneous=True)
Kn = (n+1+k)/(n+1-k)            # K(n+1,k)/K(n,k)
Kk = -(n-k)*(n+1+k)/(k+1)**2     # K(n,k+1)/K(n,k)
def monos(syms,deg):
    out=[sp.Integer(1)]
    for d in range(1,deg+1):
        for c in itertools.combinations_with_replacement(syms,d): out.append(sp.Mul(*c))
    return out
def find_cert(w, gsyms, gdeg, dk=3, dn=3, E=3, seed=1):
    """w: weight (in symbols), returns g or None"""
    lhs = Kn*shift_n(w) - w                      # (t(n+1,k)-t(n,k))/K(n,k)
    ms = monos(gsyms,gdeg)
    unknowns=[]; g=0
    den=(k-n-1)*(n+1)**E*k**0
    for M in ms:
        P=0
        for i in range(dk+1):
            for j in range(dn+1):
                c=sp.Symbol('c%d'%len(unknowns)); unknowns.append(c); P+=c*k**i*n**j
        g+=P/den*M
    rhs = Kk*shift_k(g) - g
    expr = sp.expand(sp.together(lhs-rhs).as_numer_denom()[0]) if False else None
    # collect over harmonic symbols, then sample (n,k)
    diff = lhs-rhs
    allsyms=[Hk,H2k,Hnk,H2nk,H2k_,Hn]
    poly = sp.Poly(sp.expand(diff*0+diff), *allsyms)  # may be slow; coefficients rational in n,k
    eqs=[]
    rnd=random.Random(seed)
    for mono,coef in poly.terms():
        f=sp.lambdify((n,k)+tuple(unknowns),coef,'sympy')
        for _ in range(len(unknowns)//max(1,len(poly.terms()))+12):
            nv=sp.Rational(rnd.randint(3,500),rnd.randint(2,37)); kv=sp.Rational(rnd.randint(3,500),rnd.randint(2,37))
            eqs.append(sp.nsimplify(coef.subs({n:nv,k:kv})))
    sol=sp.linsolve(eqs,unknowns)
    if not sol: return None
    s=list(sol)[0]
    sub={u:v for u,v in zip(unknowns,s)}
    free=set().union(*[sp.sympify(v).free_symbols for v in s]) & set(unknowns)
    sub={u:(sp.sympify(v).subs({f_:0 for f_ in free})) for u,v in sub.items()}
    gg=sp.simplify(g.subs(sub))
    # rigorous check
    chk=sp.simplify(sp.together(lhs-(Kk*shift_k(gg)-gg)))
    return gg if chk==0 else ('fail',chk)
if __name__=='__main__':
    print(find_cert(1/k, [], 0, dk=2, dn=0, E=2))
