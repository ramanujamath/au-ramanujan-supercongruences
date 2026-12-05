from sympy import *
L,q,q3=symbols('L q q3',real=True)
w=symbols('w')
def red(e):  # reduce polynomial in w mod w^2+w+1, after clearing via sqrt form
    ww=(-1+sqrt(-3))/2
    e=nsimplify(simplify(expand(e.subs(w,ww))))
    # express a+b*w
    a,b=symbols('a b')
    re_,im_=e.as_real_imag()
    bb=simplify(im_/ (sqrt(3)/2)); aa=simplify(re_+bb/2)
    return expand(aa)+expand(bb)*w
for cls in (1,2):
    c3=1 if cls==1 else -1
    wp = w if cls==1 else w**2
    al=(2+w)/3; be=(1-w)/3
    alp = al if cls==1 else be; bep = be if cls==1 else al
    Li1w=Rational(1,2)*(wp-1)*q3; Li1al=q3/2
    L2w=(Rational(3,4)*(c3+1)+Rational(3,2)*w)*L
    L2w2=L2w/wp
    L2mw=(L2w2/2-(1+wp)*L2w)/(1-wp)
    L2mw2=-L2mw/wp
    L2omw=-(wp*L2w+Li1w**2/2)/(1-wp)
    L2al=L2omw/(1-wp)
    L2be=-(alp*L2al+Li1al**2/2)/bep
    th=1+2*w
    S8=2*Li1al; S9=2*(L2al+L2be); S13=2*c3*(th/3)*(L2mw-L2mw2); S18=(-wp/3)*L2w+2*alp*L2mw
    print('class p=%d mod 3'%cls)
    for n,e in [('Li2(w)',L2w),('Li2(-w)',L2mw),('Li2(-w^2)',L2mw2),('Li2(alpha)',L2al),('Li2(beta)',L2be),('S8',S8),('S9',S9),('S13',S13),('S18',S18)]:
        print('  ',n,'=',red(e))
