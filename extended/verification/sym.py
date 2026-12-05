from sympy import *
L,q,q3=symbols('L q q3')
w=(-1+sqrt(-3))/2
for cls in (1,2):
    c3=1 if cls==1 else -1
    wp = w if cls==1 else w**2          # omega^p
    al=(2+w)/3; be=(1-w)/3
    alp = al if cls==1 else be           # alpha^p
    bep = be if cls==1 else al
    Li1w=Rational(1,2)*(wp-1)*q3; Li1al=q3/2
    L2w=(Rational(3,4)*(c3+1)+Rational(3,2)*w)*L
    L2w2=L2w/wp
    L2mw=(L2w2/2-(1+wp)*L2w)/(1-wp)
    L2mw2=-L2mw/wp
    L2omw=-(wp*L2w+Li1w**2/2)/(1-wp)
    L2al=L2omw/(1-wp)
    L2be=-(alp*L2al+Li1al**2/2)/bep
    th=1+2*w
    S8=2*Li1al; S9=2*(L2al+L2be)
    S13=2*c3*(th/3)*(L2mw-L2mw2)
    S18=(-wp/3)*L2w+2*alp*L2mw
    Hm=-2*q
    Rfull=-4*Hm*S8-2*S18+4*S13-2*S9
    tail=-5*c3*L
    R=Rfull+2*tail
    print(cls, nsimplify(simplify(expand(Rfull))), '|', simplify(expand(R-(10*c3*L+8*q*q3+q3**2))))
