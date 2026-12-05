import sympy as sp
p,q,B,c4=sp.symbols('p q B c4')
m=(p-1)/2
# a "Prod" is a dict of multiplicative factors:
# 'R': exact rational function of p; 'P': power of p; 'W': power of (p-1)!; 'M': power of m!;
# 'E': {a:exp} for E_a=prod_{i<p}(1+ap/i); 'F': {a:exp} for F_a=prod_{i<=m}(1+ap/i); 'two': power of 2 (linear in p); 'sign': power of -1 (linear in p,m)
def one(): return {'R':sp.Integer(1),'P':0,'W':0,'M':0,'E':{},'F':{},'two':0,'sgn':0}
def mul(x,y,e=1):
    z=dict(x); z['E']=dict(x['E']); z['F']=dict(x['F'])
    z['R']=x['R']*y['R']**e; 
    for key in ('P','W','M','two','sgn'): z[key]=x[key]+e*y[key]
    for key in ('E','F'):
        for a,v in y[key].items(): z[key][a]=z[key].get(a,0)+e*v
    return z
def fact(a,kind,r):
    """(a p + b)! with b=r | m+r | p-1-r"""
    z=one(); z['P']=a; z['R']=sp.factorial(a); z['W']=a
    for j in range(1,a): z['E'][j]=z['E'].get(j,0)+1
    if kind=='r':
        z['R']*=sp.factorial(r)*sp.prod([1+a*p/i for i in range(1,r+1)])
    elif kind=='m':
        z['M']+=1
        if r>=0:
            z['R']*=sp.prod([m+i for i in range(1,r+1)])*sp.prod([1+a*p/(m+i) for i in range(1,r+1)])
        else:
            z['R']/=sp.prod([m-i for i in range(0,-r)])*sp.prod([1+a*p/(m-i) for i in range(0,-r)])
        if a: z['F'][a]=z['F'].get(a,0)+1
    elif kind=='P':
        z['W']+=1
        z['R']/=sp.prod([p-1-i for i in range(r)])*sp.prod([1+a*p/(p-1-i) for i in range(r)])
        if a: z['E'][a]=z['E'].get(a,0)+1
    return z
def num(c): z=one(); z['R']=sp.sympify(c); return z
def half(a,kind,r,twoN_spec,N_spec):
    """(1/2)_N = (2N)!/(4^N N!) ; twoN_spec,N_spec are fact() args; N value given separately via r"""
    raise NotImplementedError
def finish(z):
    """eliminate m!^2 = c4 (p-1)!/D, D=F_{-1}; return simplified dict"""
    z=dict(z); z['F']=dict(z['F'])
    M=z['M']; assert M%2==0, z
    k=M//2
    z['W']+=k; z['M']=0; z['R']*=c4**k; z['F'][-1]=z['F'].get(-1,0)-k
    assert z['W']==0, ('Wilson left',z['W'])
    return z
# log expansions mod p^4 (relative), Lehmer & Glaisher
Hm=-2*q+p*q**2-sp.Rational(2,3)*p**2*q**3-sp.Rational(7,12)*p**2*B
H2m=sp.Rational(7,3)*p*B; H3m=-2*B
def logF(a): return a*p*Hm-a**2*p**2*H2m/2+a**3*p**3*H3m/3
def logE(j): return -sp.Rational(1,3)*(j+j**2)*p**3*B
def logs(z,order=4):
    L=sum(v*logE(a) for a,v in z['E'].items())+sum(v*logF(a) for a,v in z['F'].items())
    # 2^{two}: two = alpha*(p-1)+beta
    two=sp.expand(z['two']); al=sp.Poly(two,p).coeff_monomial(p); be=two.subs(p,1)
    L+=al*(p*q-p**2*q**2/2+p**3*q**3/3)
    return sp.expand(L), 2**be
def evaluate(z,order=4):
    L,c2=logs(z)
    R=sp.simplify(z['R']*c2)
    ser=sp.series(R*sp.exp(L),p,0,order).removeO()
    return sp.expand(ser), z['P'], R, L
