"""Fraction checks plus an independent Buchdahl spin calculation via two Frobenius systems."""
import re
from collections import Counter
from fractions import Fraction as F
import mpmath as mp
import sympy as sp

def interval(token):
    a,b,p=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',token).groups())
    assert a<=b
    return F(a,10**p),F(b,10**p)

def check():
    expected={('grid',n,str(s)) for n in range(6) for s in (1,3,6,10,16,24,30)}
    expected.update(('match',n,t) for n in range(1,6) for t in ('1000','100000'))
    expected.add(('limit',0,'B'))
    values={}
    widths=Counter()
    for line in open('certificates.txt'):
        tag,i,s,*rest=line.split()
        i=int(i)
        key=tag,i,s
        expected.remove(key)
        assert len(rest)==(8 if tag=='match' else 5)
        five=list(map(interval,rest[-5:]))
        values[key]=five
        for l,h in five:
            assert l>0 and h-l<=F(2,10**42)
            widths[(h-l)*10**42]+=1
        (a,b),(u,v),_,(x,y),_=five
        assert b<F(1,2) and u*2<=3*b**5*y and v*2>=3*a**5*x
        if tag=='match':
            (lo,hi),left,right=map(interval,rest[:3])
            assert 0<lo<hi and hi*(i+2)<i and left[0]>0>right[1] and x<=int(s)<=y
        elif tag=='grid':
            p=F(int(s),100)
            if i: assert p*(i+2)<i
            else: assert a<=(1-((1+p)/(1+3*p))**2)/2<=b
        print(tag,i,s,'ok',*(format(float(l),'.10g') for l,h in five))
    assert not expected
    print('Coverage complete. Widths in units of 1e-42:',dict((int(k),v) for k,v in widths.items()))
    for t in ('1000','100000'):
        for col,order in ((2,range(5,0,-1)),(4,range(1,6))):
            seq=[values['match',j,t][col] for j in order]
            assert all(a[1]<b[0] for a,b in zip(seq,seq[1:]))
            for sample in [seq,seq[2:] if col==2 else seq[:-2]]:
                scale=10**36
                lo=100*(sample[-1][0]/sample[0][1]-1)
                hi=100*(sample[-1][1]/sample[0][0]-1)
                print(t,'I' if col==2 else 'Q','n<=',len(sample)/2,'pct',lo*scale//1,-(-hi*scale//1),'x 1e-36')
    return values['limit',0,'B']

def spin(terms):
    # z=tan(chi/2)^2, r=sin chi. Solve for both particular metric fields.
    z=sp.Symbol('z')
    f=(1-z)**2/(1+z)**2
    b=2*(1-z)/(1+z)**2
    nu=2/(1-z)
    fluid=2*(1+z)/(1-z)**2
    a=(1-z)/(2*(1+z))
    drag=a*sp.Matrix([[0,1],[4*fluid,fluid-3]])
    grav=a*sp.Matrix([[1-2*nu,-2/b],[-2*nu,0]])
    source=a*sp.Matrix([[nu-1/(2*b),nu+1/(2*b)],[1+nu,1+nu]])*sp.diag(2*f/3,8*f*fluid/3)
    # Clear all denominators before equating powers of the stereographic radius.
    def coefs(M):
        den=sp.lcm([sp.cancel(q).as_numer_denom()[1] for q in M])
        def vec(p):
            return [int(x) for x in reversed(sp.Poly(sp.cancel(p),z).all_coeffs())]
        return vec(den),[[vec(den*M[i,j]) for j in range(M.cols)] for i in range(2)]
    def solve(M,l,inh=None):
        den,mat=coefs(M)
        A,B=[],[]
        if inh is None: A.append(mp.mpf(1)); B.append(2*l)
        arrays=[A,B]+(inh or [])
        for n in range(len(A),terms):
            rows=[]
            for i in range(2):
                r=-sum(den[j]*(n-j+l)*arrays[i][n-j] for j in range(1,min(n+1,len(den))))
                for k,poly in enumerate(mat[i]):
                    r+=sum(poly[j]*arrays[k][n-j] for j in range(int(k<2),min(n+1,len(poly))))
                rows.append(r)
            m,h=rows
            u,v=(n+l)*den[0]-mat[0][0][0],-mat[0][1][0]
            w,y=-mat[1][0][0],(n+l)*den[0]-mat[1][1][0]
            A.append((m*y-h*v)/(u*y-w*v))
            B.append((h*u-m*w)/(u*y-w*v))
        return A,B
    alpha=(mp.sqrt(33)-1)/4
    W,D=solve(drag,alpha)
    def sq(L): return [mp.fdot(L[:k+1],L[k::-1]) for k in range(terms)]
    H,V=solve(grav.row_join(source),2*alpha-1,[sq(D),sq(W)])
    t=mp.mpf('.5')
    w,d,h,v=[mp.polyval(arr[::-1],t)*t**power for arr,power in
             [(W,alpha),(D,alpha),(H,2*alpha-1),(V,2*alpha-1)]]
    c=mp.mpf(4)/9
    I=d/(6*(w+d/3)*c**3)
    Z=1/c-1
    Q=lambda s: mp.legenq(2,0,s,type=3).real
    Hd=lambda s:(s*s-1)*mp.diff(Q,s,2)
    hd,vd=Hd(Z),-2*mp.diff(Q,Z)
    j2=(d/6)**2*(2*c)
    # Finite exterior tide: y=5-3. Match unit r^2 tide and the decaying branch.
    ratio=(2*Z/c-2*(Z**2-1))/(2*hd-mp.diff(Hd,Z)/c)
    love=4*c**5*ratio/5
    hom=-mp.mpf(8)/3
    K,_=mp.lu_solve([[hd,-1],[vd,-hom]],[h-j2*(1+1/c),v+j2])
    return c,love,I,2*love/(3*c**5),1+8*c**4*K/(5*j2)
if __name__=='__main__':
    box=check()
    mp.mp.dps=92
    a,b=spin(228),spin(316)
    for name,x,y,(lo,hi) in zip(['C','k2','I','Lambda','Q'],a,b,box):
        print(name,mp.nstr(y,63),'change',mp.nstr(abs(x-y),4))
        assert lo.numerator<lo.denominator*y and hi.denominator*y<hi.numerator
        assert abs(x-y)<mp.mpf('1e-57')
    print('PASS all endpoint intervals (independent numerical Frobenius check)')
