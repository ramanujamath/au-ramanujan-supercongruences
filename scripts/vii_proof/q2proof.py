exec(open('d2sums.py').read().split("data={p:")[0])
def Hh(n,s=1): return sum(Fr(1,i**s) for i in range(1,n+1))
def K(n,k): return (-1)**k*comb(n,k)*comb(n+k,k)
ok1=ok2=ok3=True; R={}
for p in primes:
    m=(p-1)//2
    for k in range(1,m+1):
        D=Hh(2*k)-Hh(k)
        if unitmod(D-Fr(1,2)*(Hh(m+k)-Hh(k)-Hh(m)),p,0)!=0: ok1=False
    Q2=sum(Fr(comb(2*k,k)**2,16**k*k*k)*(Hh(2*k)-Hh(k)) for k in range(1,m+1))
    viaK=Fr(1,2)*sum(Fr(K(m,k),k*k)*(Hh(m+k)-Hh(k)-Hh(m)) for k in range(1,m+1))
    if unitmod(Q2-viaK,p,0)!=0: ok2=False
    if unitmod(viaK-Fr(1,2)*(2*Hh(m)*Hh(m,2)-Hh(m,3)),p,0)!=0: ok3=False
    R[p]=sum(Fr(comb(2*k,k)**2,16**k*k)*sum(Fr(1,(2*i-1)**2) for i in range(1,k+1)) for k in range(1,m+1))
print('D_k == (H_{m+k}-H_k-H_m)/2 mod p:',ok1,'| Q2 == K-form:',ok2,'| K-form == (2H_m H2_m - H3_m)/2 exactly-mod-p:',ok3)
peel('R = sum lambda_k O2_k / k',R,1)
