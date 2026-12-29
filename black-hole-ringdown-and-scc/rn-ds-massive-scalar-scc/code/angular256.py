if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""One-thread independent scalar proof with python-flint. No target import, parsed constants or C++ wrapper."""
from flint import arb as A,ctx
from math import prod
from itertools import combinations
ctx.prec=256
ctx.threads=1
def run():
    count=0
    def pos(label,gap):
        nonlocal count
        gap=A(gap)
        if not (gap.is_finite() and gap>0):raise ArithmeticError((label,gap))
        print(label,gap.str(18))
        count+=1
    print('Arb bits',ctx.prec)
    # Viète and logarithmic residues directly from Delta.
    b,p,c=A(63)/64,A(1),A(3)
    d=-b-p-c
    roots=[b,p,c,d]
    L=-1/sum(prod(I) for I in combinations(roots,2))
    M=-L*sum(prod(I) for I in combinations(roots,3))/2
    Q=-L*prod(roots)
    def residue(i):
        y=roots[i]
        return y*y/abs(-L*prod(y-v for j,v in enumerate(roots) if j!=i))
    H,Tp,Tc=map(residue,range(3))
    G=A(7)/2500
    s=A(9)/1000
    pos('mass',M);pos('charge-square',Q);pos('L',L)
    pos('positive half-gravity',1/(4*H))
    pos('Cauchy slack',G-1/(4*H))
    for label,T in [('event',Tp),('cosmological',Tc)]:
        pos(label+' nonresonance',1/(2*T)-G)
    pos('mass-square coverage',M*M*s-A(8)**2/10000)
    pos('Mmu lower rounding',M*s.sqrt()-A(83776968047)/10**12)
    pos('Mmu upper rounding',A(83776968048)/10**12-M*s.sqrt())
    C=(p-d)/(c-p)
    D=C*(c-b)/(b-d)
    R=D.sqrt()
    h=1/(L*(c-p)*(b-d))
    w=R/C
    for name,val in [('D>1',D-1),('R>1',R-1),('D>R',D-R),('C>D',C-D),('eta',w),
                     ('eta<1',1-w),('Z min',(1-w)**2),('2L-s',2*L-s),('h',h-A(3)/2)]:pos(name,val)
    # Secant intercept, secant slope and two recovered boundary squares.
    a,k,c1,c2=A(83)/500,A(509)/250,A(17)/25,A(27)/50
    left=2*L*h*((c*C+d*R)/(C+R))**2
    right=2*L*h*((c*C-d*R)/(C-R))**2
    K=(right-left)/4
    pos('intercept',a-left);pos('slope',k-K)
    pos('first square',K*w-c1)
    pos('second square',h*(2*L-s)*(c-d)**2*w**2/2-c2)
    E=Tp-H; U=D*Tp-H; N=(1+D)*Tc+U; q=18*L*h-D/C
    I=R*(2*Tc+E); J=2*R*Tc*E; F=(R*E)**2
    for name,val in [('E',E),('Tc',Tc),('U',U),('I',I),('N',N),('imag sign',1-4*Tc*G),
                     ('J lower',J-34),('J upper',35-J),('F upper',13-F),('diagonal',90-4*Tc*U)]:pos(name,val)
    v=A(9)/20
    # Uniform in n>=2 by dividing by n^2 and replacing 1/n by 1/2.
    pos('tail real',R-I*G/2-k/4-v)
    pos('tail small frequency',2*v*J-F-J**2/(4*144))
    pos('tail all frequencies',50-J-F/(2*v))
    offset=k-R-(c1+2*c2)*w
    pos('first real lower',offset-J*G**2-A(2)/5)
    pos('first real upper',A(1)/2-offset-I*G)
    pos('first imaginary loss',52-J-F/(2*(A(2)/5)))
    row0=q-N*G-a-2*k+c1*(1+w*w)+c2*(1+4*w*w)-A(3)/8
    pos('row zero constant',row0+A(21)/10)
    pos('lost edge',A(11)/10-(k-R+I*G))
    pos('row one correction',c1+c2-A(6)/5)
    d1=(R-1)**2;d2=N-I
    pos('convexity',d1);pos('growth',d2)
    pos('constant',q-R-a-d2*G-2*J*G**2+A(1)/50)
    pos('completed square',A(3)/10-(d2*G)**2/d1)
    pos('row one linear',A(1)/100-2*d2*G)
    # Generate charges from Young's inequality rather than use rounded net row formulae.
    def rows(extra):
        return [(A(21)/10,90+A(3)/4*52),
                (A(3)/100+A(11)/10-A(6)/5+A(4)/3/2,90+A(4)/3*52+extra),
                (A(32)/100,A(90)+2*extra)]
    for i,(base,coeff) in enumerate(rows(0)):pos('small row '+str(i),3-base-coeff/144)
    pos('discrete jump',A(320)/144-2)
    for i,(base,coeff) in enumerate(rows(50)):
        pos('large coefficient '+str(i),210-coeff)
        pos('large row '+str(i),6*(A(3)/2-coeff/320)-base)
    pos('common large bound',6*(A(3)/2-A(210)/320)-A(21)/10)
    # Extra static trapping and deformation conditions.
    peak=(-3*M+(9*M**2-8*Q).sqrt())/(4*Q)
    other=-3*M/(2*Q)-peak
    pos('peak left',peak+1);pos('peak right',-A(1)/3-peak);pos('other critical point',-1-other)
    f=peak**2+2*M*peak**3+Q*peak**4-L
    fpp=2+12*M*peak+12*Q*peak**2
    pos('potential at peak',f)
    pos('half trapping rate minus G',(-f*fpp/2).sqrt()/2-G)
    a0=A(11)/50; e=a0*(1+a0**2)
    pos('spiral power numerator',(a0+e)/12-G)
    pos('right disk avoids zero',A(2)/3+peak)
    pos('right disk avoids p',1+peak)
    pos('left disk avoids c',-A(1)/3-peak)
    w0=(1/b-1)/(peak+1)
    pos('inner radius',w0);pos('inner radius upper',1-w0)
    pos('inner angle',2-abs((a0+e)*w0.log()+e*(1-w0)))
    print('PASS positive margins',count)
if __name__=='__main__':run()
