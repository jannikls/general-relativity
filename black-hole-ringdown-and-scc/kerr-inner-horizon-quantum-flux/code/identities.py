from fractions import Fraction as Q
from itertools import product
def need(test,label):
    if not test:raise ValueError(label)
def geometry():
    # 3-4-5 and 5-12-13 triangles keep d rational.
    n = 0
    for (a,d),t,s in product([(Q(4,5),Q(3,5)),(Q(12,13),Q(5,13))],
                              [Q(1,2),Q(1,20),Q(1,10**8)], [Q(0),Q(9,25),Q(1)]):
        r = 1-d+t*d
        A = r*r+a*a
        sigma = A-a*a*s
        delta = A-2*r
        b = -delta/A**2
        B = 1+b*a*a*s
        gamma = 2*a*r/(A*A*B)
        omega = a/(2*(1-d))
        need(1-a*omega*s-(a/A-omega)*a*s==sigma/A>0,'rotation determinant')
        direct = -1+A*s*omega**2+2*r*(1-a*omega*s)**2/sigma+sigma*delta/A**2
        square = sigma*b*(1/B-1)+A*A*B*s*(omega-gamma)**2/sigma
        need(direct==square,'metric contraction')
        if not s:
            need(square==0,'pole')
        else:
            need(direct!=sigma*b/B+A*A*B*s*(omega-gamma)**2/sigma,'missing radial term')
        # Change variables in the wave operator on a nonconstant test W(r).
        W1,W2 = 3*r*r,6*r
        dr = delta/A
        alpha_dot = -2*a*r*dr/A**2
        need(alpha_dot==2*a*r*b/A, 'rotation derivative')
        d2r = dr*((2*r-2)*A-2*r*delta)/A**2
        lhs = 2*(r-1)*W1+delta*W2
        rhs = 2*r*dr*W1+A**2/delta*(d2r*W1+dr**2*W2)
        need(lhs==rhs and lhs!=rhs-2*r*dr*W1,'tortoise chain rule')
        n += 1
    print('PASS',n,'exact metric, determinant and wave-operator tests')

def algebra():
    count = 0
    for x,y,j,u,v in product(map(Q,['.4','1.2','3']),map(Q,['.15','.5','1.1']),
                             map(Q,['.3','2']),map(Q,['-.2','3']),map(Q,['.1','-.5'])):
        if x<=y:
            continue
        D = x/y
        T = (1+D**2-u*u-v*v)/(2*D)
        J = (D**2-u*u-v*v)*j/D
        need(J==j*(2*T-1/D) and J!=j*(2*T-D),'path sign')
        need((j/(x*y)-J)/2==j*((y+1/y)/(2*x)-T),'thermal reduction')
        count += 1
    # Lower-left transfer entry and both endpoint momenta, with complex data.
    for a,b,n in product([Q(1,4),Q(2)],[Q(2,7),Q(3)],[Q(13,2),Q(81,2)]):
        # Product of positive shears [[1,0],[a,1]] [[1,b],[0,1]]
        # acting on Z=3-i and Z_*/n=1+2i.
        C = a
        j = n*7
        real,imag = n*(3*a+1+a*b), n*(-a+2*(1+a*b))
        need(n*(imag-2*real)==-n*C*j,'transfer current')
        need((n*C*j)**2<=5*n*n*(real**2+imag**2),'turning points')
    print('PASS',count,'rational continuation identities and eight real transfer tests')

