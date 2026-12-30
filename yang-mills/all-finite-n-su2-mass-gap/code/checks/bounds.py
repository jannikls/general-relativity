"""Tail reductions by rational arithmetic. No special-function library."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import re
def sturm(a):
    s=[a,[i*x for i,x in enumerate(a)][1:]]
    while len(s[-1])>1:
        r=s[-2][:];p=s[-1]
        while len(r)>=len(p):
            x=Q(r[-1],p[-1])
            for i,v in enumerate(reversed(p),1):r[-i]-=v*x
            while r and not r[-1]:r.pop()
        assert r
        s.append([-x for x in r])
    def changes(lst):
        a=[x for x in lst if x]
        return sum(x*y<0 for x,y in zip(a,a[1:]))
    left=changes([sum(c*Q(577,1000)**j for j,c in enumerate(p)) for p in s])
    right=changes([p[-1] for p in s])
    assert left==right and a[-1]>0 and 3*577**2<10**6
    print('Sturm variations',left,right)
def transport(s):
    # f/q = F. Compute derivatives by quotient rule.
    def diff(a,b):
        def parts(p):
            return sum(c*s**i for i,c in enumerate(p)),sum(i*c*s**(i-1) for i,c in enumerate(p) if i)
        u,v=parts(a);w,z=parts(b)
        return u/w,(v*w-z*u)/(3*s*w*w)
    f,df=diff([0,-3,0,3],[-1,0,3])
    b,db=diff([-1,0,0,-6,-9],[0,0,-6,-6,18,18])
    h,dh=diff([-2,-4,-2,-2,9,37,45,15],[0]*5+[18,54,54,18])
    x=(3*s*s-1)/2
    assert 3*f*f/2==x+1/(2*x*x)-Q(3,2) and df-2*f*b==1
    assert 4*db-8*b*b-2*f*h==-Q(5,3)
    return 36*s**4*(s+1)**2*(3*s*s-1)**2*(200*(db-b*b)+11),324*s**10*(s+1)**6*(dh-6*b*h-h*h)
def recover(v):
    c=[Q(0)]*len(v);p=[Q(1)]
    for k in range(len(v)):
        for i,u in enumerate(p):c[i]+=v[0]*u
        v=[(a-b)/(k+1) for a,b in zip(v[1:],v)]
        p=[x-k*y for x,y in zip([0]+p,p+[0])]
    return c
def partner():
    # Denominators in df, db, dh clear with 3s and squared displayed
    # denominators. Degree < 50 for every cleared identity.
    for i in range(1,55):transport(Q(i))
    f,g=zip(*(transport(Q(i)+Q(1,2)) for i in range(52)))
    p=recover([transport(Q(i))[0] for i in range(1,53)])
    a=[-1000,-1200,4800,6000,3996,11592,5220,-15552,-15012,7128,3564]
    assert p[:11]==[sum(a[k]*comb(k,j) for k in range(j,11)) for j in range(11)] and not any(p[11:])
    sturm(a)
    k=recover(list(g))
    assert min(k[:15])>0 and not any(k[15:])
    print('transport identities, shifted K-H^2 signs',len(k[:15]))
def analytic():
    # The worst negative slope for h=0 is at z=1/60.
    z=Q(1,60); q=Q(433,1000)
    assert 16*q*q<3
    c=Q(2,3)+Q(46,100)*z
    assert c<Q(675,1000) and 3*c*c<3*Q(46,100)
    assert (1-c*z)**2*Q(1025,1000)>1
    def loss(j):return Q(11,400)+Q(5*j*(j+1),12)
    floors=[]
    for j in range(3):
        def radial(t):
            return -Q(3,8)*(Q(2,3)+Q(46,100)*t)+(2*j+1)*q*(1+t/3)-loss(j)*Q(1025,1000)*t
        floors.append(min(radial(0),radial(z)))
    for h,c,y,r in [(4,Q(195,100),Q(104,100),Q(98,100)),(8,Q(44,10),Q(11,10),Q(95,100))]:
        assert 3*c+max(0,3*c*c-h*(h-2))*z+c**3*z*z<2*h-2
        assert (1+h*z)*(1+(h-2)*z)<y**3 and y*r*r<1
        for j in range(1+(h==4)):floors.append(Q(3,8)*c+(2*j+1)*q*r-loss(j)*z)
    coarse=[Q(i,1000) for i in [182,1038,1880,1150,1980,2050]]
    assert min(a-b for a,b in zip(floors,coarse))>0
    # Gamma induction difference is a/100 - 3/50.
    for t in range(1,6):
        a=Q(t)
        assert (a+Q(1,2))**2*(a-Q(6,25))-a*a*(a+Q(19,25))==(a-6)/100
    G,R,T,A,P,B=coarse
    f=Q(190,1000)
    assert (1+Q(13,25))/8==f
    r=f+Q(4,8)+Q(3,8);a=f+1
    rad=min(2*G+T,G+2*R)+5*(G-f)+R-r
    ang=min(2*G+P,G+A+R)+2*(G-f)+A-a
    rest=min(2*G+B,G+2*A)
    assert min(rad,ang,rest)-Q(9,8)==Q(1052,1000)
    print('analytic offsets',*[v-Q(9,8) for v in [rad,ang,rest]],'odd',Q(9,8)+3*G)
    assert 1034+66==1100 and 1034+15<1052
    assert 1139*10**7<12441493304<12441493469<12444*10**6
    assert 2*150626582**3<189777602**3<189777950**3<2*150626859**3
    assert 2*(1100*10**5)**3<189777602**3<189777950**3<2*(15069*10**4)**3
    m=re.findall(r'^\$(\d+)m_(\d)\$&\$([0-9,-]+)\$',Path('paper.tex').read_text(),re.M)
    with open('moments','w') as f:
        for den,j,nums in m:
            a=list(map(int,nums.split(',')))
            print(den,j,len(a),*a,file=f)
if __name__=='__main__':partner();analytic()
