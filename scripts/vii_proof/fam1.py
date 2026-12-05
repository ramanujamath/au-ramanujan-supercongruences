exec(open('halg.py').read())
K=lambda x,k:(-1)**k*comb(x,k)*comb(x+k,k)
A={0:sp.Integer(1),1:-2*H1,2:2*A2+2*H1**2,
   3:sp.Rational(4,3)*H3-4*A3+8*N-4*H1*A2-sp.Rational(4,3)*H1**3}
for j in (1,2,3):
    eq=(n+1)**2*A[j]+(2*n+3)*S(A[j],1)-2*(2*n+3)*S(A[j-1],1)-(n+2)**2*S(A[j],2)
    print(f'order e^{j}: recurrence residual simplifies to 0:',sp.simplify(sp.expand(eq))==0)
# initial values: A_j(0), A_j(1) from definition
def e2(vals):
    s1=sum(vals,Fr(0)); s2=sum((v*v for v in vals),Fr(0)); return (s1*s1-s2)/2
def Adef(x,j):
    tot=Fr(0)
    for k in range(1,x+1):
        hv=[Fr(1,i) for i in range(1,k)]
        w={1:Fr(1),2:sum(hv,Fr(0)),3:e2(hv)}[j]
        tot+=K(x,k)*w/k
    return tot
for j in (1,2,3):
    print(f'A_{j} initial n=0,1 match:',all(ev(A[j],x)==sp.Rational(Adef(x,j).numerator,Adef(x,j).denominator) for x in (0,1,2,3,4)))
