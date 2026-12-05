exec(open('zpair.py').read().split("# G from telescoping")[0])
import au_padic_check as A
def Gc(n,k):  # closed form
    f=Fz(n,k); return f*Fr(32*n**3)/((2*n+2*k-1)*(20*n*n-12*n*k+8*n-2*k+1)) if f else Fr(0)
# verify WZ exactly
for nn in range(0,10):
    for kk in range(1,8):
        assert Fz(nn,kk-1)-Fz(nn,kk)==Gc(nn+1,kk)-Gc(nn,kk), (nn,kk)
print('WZ relation F(n,k-1)-F(n,k)=G(n+1,k)-G(n,k) verified exactly')
def red(x,p,N):
    num,den=x.numerator,x.denominator; v=0
    if num==0: return 0
    while num%p==0: num//=p; v+=1
    while den%p==0: den//=p; v-=1
    assert v>=0; return p**v*num*pow(den,-1,p**N)%p**N
for p in [13,17,19,23,29,31,37,41,43]:
    K=(p-1)//2; N=6
    S0=sum(Fz(nn,0) for nn in range(p)); SK=sum(Fz(nn,K) for nn in range(K,p)); T=sum(Gc(p,kk) for kk in range(1,K+1))
    assert S0==SK+T
    sk=red(SK,p,N); t=red(T,p,N)
    pred=(-7*pow(2,-1,p)*A.L_neg(1,p,4))%p   # coefficient of p^5 in S0 - p^2
    print(p,'S(K)-p^2 = p^5*',((sk-p*p)//p**5)%p if (sk-p*p)%p**5==0 else 'NOT p^5', '| sumG = p^5*', (t//p**5)%p if t%p**5==0 else 'NOT p^5','| total pred',pred)
