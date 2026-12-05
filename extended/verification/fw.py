# arithmetic in F_p[w]/(w^2+w+1)
class E:
    def __init__(s,a,b,p): s.a=a%p; s.b=b%p; s.p=p
    def __add__(s,o): o=s.c(o); return E(s.a+o.a,s.b+o.b,s.p)
    __radd__=__add__
    def __neg__(s): return E(-s.a,-s.b,s.p)
    def __sub__(s,o): return s+(-s.c(o))
    def __rsub__(s,o): return s.c(o)-s
    def c(s,o): return o if isinstance(o,E) else E(o,0,s.p)
    def __mul__(s,o):
        o=s.c(o); a,b,c,d=s.a,s.b,o.a,o.b
        # (a+bw)(c+dw)=ac+(ad+bc)w+bd w^2, w^2=-1-w
        return E(a*c-b*d, a*d+b*c-b*d, s.p)
    __rmul__=__mul__
    def conj(s): # w->w^2=-1-w
        return E(s.a-s.b,-s.b,s.p)
    def norm(s): x=s*s.conj(); return x.a
    def inv(s): n=s.norm(); assert n%s.p; ni=pow(n,-1,s.p); x=s.conj(); return E(x.a*ni,x.b*ni,s.p)
    def __truediv__(s,o): return s*s.c(o).inv()
    def __rtruediv__(s,o): return s.c(o)*s.inv()
    def __pow__(s,n):
        if n<0: return s.inv()**(-n)
        r=E(1,0,s.p); x=s
        while n:
            if n&1: r=r*x
            x=x*x; n>>=1
        return r
    def __eq__(s,o): o=s.c(o); return s.a==o.a and s.b==o.b
    def __repr__(s): return f"({s.a}+{s.b}w)"
def Li(d,x,p):
    r=E(0,0,p); xk=E(1,0,p)
    for k in range(1,p):
        xk=xk*x; r=r+xk*pow(pow(k,d,p),-1,p)
    return r
