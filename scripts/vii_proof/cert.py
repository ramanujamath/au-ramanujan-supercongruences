import sympy as sp
n,k=sp.symbols('n k')
rK=(n+1+k)/(n+1-k)                      # K(n+1,k)/K(n,k)
sK=-(n-k)*(n+k+1)/(k+1)**2              # K(n,k+1)/K(n,k)
def solve_cert(w, lower, deg=3):
    # find c_j(n) and R(n,k)=P(k)/(k^a (n+1-k)) poly ansatz s.t. identity holds
    cs=sp.symbols('c0:%d'%len(lower))
    rs=sp.symbols('r0:%d'%(deg+1))
    for den in [1,k,(n+1-k),k*(n+1-k),k**2,k**2*(n+1-k)]:
        R=sum(rs[i]*k**i for i in range(deg+1))/den
        expr=(rK-1)*w - sum(cs[j]*lower[j] for j in range(len(lower))) - (sK*R.subs(k,k+1)-R)
        num=sp.numer(sp.together(expr))
        eqs=sp.Poly(sp.expand(num),k).coeffs()
        sol=sp.solve(eqs,list(cs)+list(rs),dict=True)
        if sol:
            s=sol[0]; Rs=sp.factor(R.subs(s).subs({r:0 for r in rs}))
            return {str(c):sp.factor(s.get(c,c)) for c in cs}, Rs
    return None
print('K/k^2 vs [K/k]:',solve_cert(1/k**2,[1/k]))
print('K/k^3 vs [K/k^2, K/k]:',solve_cert(1/k**3,[1/k**2,1/k]))
print('K/k^4 vs [K/k^3,K/k^2,K/k]:',solve_cert(1/k**4,[1/k**3,1/k**2,1/k]))
