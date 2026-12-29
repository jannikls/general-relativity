from fractions import Fraction as F
import re
from math import comb,factorial
from pathlib import Path
from rational import Box,pi_interval,root
HERE=Path('../cert')
INTERVAL = re.compile(r"(\S+) \[(-?\d+),(-?\d+)\]e-(\d+)")
def require(ok, label):
    if not ok:
        raise ValueError(label)

def parse(text):
    rows = {}
    status = []
    for line in text.splitlines():
        match = INTERVAL.fullmatch(line)
        if not match:
            status.append(line)
            continue
        key, a, b, d = match.groups()
        require(key not in rows, "duplicate interval")
        require(0 < int(b)-int(a) <= 2 and int(d) <= 125, "invalid endpoints")
        rows[key] = Box(F(int(a), 10**int(d)), F(int(b), 10**int(d)))
    return rows, status

KS={'displayed':2244894764835085360592587007385570690985,
    'shifted':53403803589883546373097208065119999068}
def box(raw,e):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-'+str(e),raw)
    require(m,'interval syntax')
    a,b=map(int,m.groups())
    require(0<b-a<=2,'endpoint width')
    return Box(F(a,10**e),F(b,10**e))

def sine(raw):
    s,status=parse(raw)
    require(not status and set(s)=={'ell','Kmu','residue','half_jump','center_factor'},'sine keys')
    mu=sum(F((-2)**j,factorial(j)**2)*(10-F(8,j+1)+F(6,2*j+1)) for j in range(61))
    err=24*F(2**61,factorial(61)**2)
    require(err<F('1e-130') and mu+err < -F(1118,945),'sine analytic tail')
    v=Box(mu-err,mu+err)
    pi=pi_interval()
    for k,target in [('ell',F(2,5)),('Kmu',v),('residue',v/2),('half_jump',pi*v/2),
                     ('center_factor',-pi*v)]:
        require(s[k].includes(target),'sine '+k)
    archived=parse((HERE/'records/bessel.txt').read_text())[0]
    for k in ['K_Bessel','K_Struve','K_mu']:
        require(archived[k].includes(s['Kmu']),'sine cross-check '+k)

def overlaps(x,y):
    return x.lo<=y.hi and y.lo<=x.hi

def quartic(name,raw):
    rows,status=parse(raw)
    required='H.prefix_plus_tail Q.prefix_plus_tail M.prefix_plus_tail H.error Q.error self.radius_ratio Lipschitz G.first_error W.first_error high_abs_moment high_forcing_moment moment_budget J0.complement_error numerator residue K2 abs_half_jump'.split()
    require(not status and list(rows)==required,'moment fields')
    x=rows['K2']
    require((x.lo,x.hi)==(F(KS[name],10**40),F(KS[name]+1,10**40)),'primal K2')
    require(x.lo>F(1,200),'primal sign')
    for key in ['self.radius_ratio','Lipschitz']:
        require(0<rows[key].lo<rows[key].hi<1,'contraction')
    for key in ['H.error','Q.error','G.first_error','W.first_error','J0.complement_error']:
        require(0<=rows[key].lo<rows[key].hi<F('1e-47'),'truncation')
    for key in ['H.prefix_plus_tail','Q.prefix_plus_tail','M.prefix_plus_tail',
                'high_abs_moment','high_forcing_moment','moment_budget']:
        require(0<rows[key].lo<rows[key].hi<200,'budget')
    m=rows['M.prefix_plus_tail']
    a=root(3)/2
    require((4*a*m/(3*880)).hi<1 and a.hi<(F(4,5)*(root(8)-2*a)).lo,'weighted tail')
    h,q=rows['H.prefix_plus_tail'],rows['Q.prefix_plus_tail']
    b=F(1) if name=='displayed' else F(3,2)
    g,w=a*h*h,a*h*q
    forcing=b*g+(w+a*h*g)/2
    j=4*forcing/(3*880-4*a*m)
    u=(forcing+a*m*j)/881
    require(overlaps(j,rows['high_abs_moment']) and overlaps(u,rows['high_forcing_moment']),'high moment estimates')
    require(rows['moment_budget'].lo>=j.hi,'peak budget')
    for tag,target in [('numerator',root(3)*x),('residue',x/2),('abs_half_jump',pi_interval()*x/2)]:
        require(overlaps(rows[tag],target),'normalization '+tag)
    refs=('records/literal.txt','records/literal_direct.txt','literal.direct') if name=='displayed' else (
        'records/base.txt','records/direct.txt','well.direct')
    for fn,field in [(refs[0],'K=2Res'),(refs[1],refs[2])]:
        bound=parse((HERE/fn).read_text())[0][field]
        require(bound.includes(x) and bound.includes(rows['numerator']/root(3)),'adjoint comparison '+name)
        require(3*bound.lo**2 < rows['numerator'].lo**2 and
                rows['numerator'].hi**2 < 3*bound.hi**2,'strict numerator comparison '+name)
    require(f'[{KS[name]},{KS[name]+1}]' in (HERE/'MOMENTS.md').read_text(),'published bracket')

def transversality():
    # Parse printed balls as rationals, independently of the C++ comparisons.
    def balls(line):
        out=[]
        for mid,rad in re.findall(r'\[(?:([-+e.0-9]+) )?\+/- ([-+e.0-9]+)\]',line):
            out.append(Box(F(mid or '0')).inflate(F(rad)))
        return out
    orig=(HERE/'geometry/bounds.txt').read_text()
    third=HERE.parent/'shot'/'records'
    sources=[orig,orig]
    if third.is_dir():
        sources.append(''.join((third/f'r2{n}.tsv').read_text() for n in range(3))+(third/'b2.tsv').read_text())
    for k,data in enumerate(sources):
        fac=(-1)**k
        r=[x for x in data.splitlines() if x.startswith(f'real {k} ')]
        require(len(r)==3,'shot count')
        a=F('2e-19') if k==2 else F('1e-19')
        for s,row in zip([-1,0,1],r):
            require(row.startswith(f'real {k} {s} nodes={k} '),'node count')
            x,y=balls(row)
            u,robin=fac*x,fac*y
            require(0<u.lo<u.hi<a,'signed exterior value')
            if s:
                margin=(F('1e-59') if k==2 else F('1e-60'))
                require((-s*robin).lo>margin>2*a**3/48**2,'Robin margin')
            else:
                require(robin.includes(0),'bracket Robin')
        b=[x for x in data.splitlines() if x.startswith(f'branch {k} U ')]
        require(len(b)==1,'variation row')
        u,y,p,z,e=balls(b[0])
        for v in [u,y]:
            require(max(abs(v.lo),abs(v.hi))<F('2e-6'),'exterior variation data')
        for v in [-fac*p,-fac*z]:
            require(10**5<v.lo<v.hi<10**6,'transverse derivative')
        require(0<e.lo<e.hi<F('1e-6'),'nonlinear remainder')
    print('PASS',len(sources),'signed Robin margins, tube errors and transverse derivatives')

def polynomial_tests():
    # Integrate the defining triangle directly by binomial expansion and
    # compare the factorial product and reversed Hilbert moment rule.
    beta=lambda i,j:F(factorial(i)*factorial(j),factorial(i+j+1))
    for p in (0,1,7,879):
        for i in range(7):
            for j in range(6):
                via_moments=sum((-1)**(r+s)*comb(i,r)*comb(j,s)*beta(r,s)/(r+s+p+2)
                                for r in range(i+1) for s in range(j+1))
                # Integral of z^p (1-x)^i (1-z+x)^j on 0 <= x <= z <= 1.
                via_triangle=sum(F((-1)**(r+l)*comb(i,r)*comb(j,l)*comb(l,m)*(-1)**m,
                                   (r+m+1)*(p+r+l+2))
                                 for r in range(i+1) for l in range(j+1) for m in range(l+1))
                require(via_moments==via_triangle,'reflected moment test')
    for n in (0,1,3,4,5,40,41,9999):
        x=y=F()
        for j in range(128):
            t=(int(j==0)+3*x-F(3,4)*y)/(4-n*n)
            require(abs(t)<=F(j+1,3)*F(4,5)**j,'off-target shift test')
            x,y=t,x
    print('PASS 168 exact reflected monomial integrals and 1024 inverse-shift coefficient tests')

def run():
    for law in KS:quartic(law,(HERE/'records'/(law+'.tsv')).read_text())
    sine((HERE/'records/sine.tsv').read_text())
    transversality()
    polynomial_tests()
    print('PASS 40-place quartic enclosures, two comparisons per law, 100-place sine enclosure')
if __name__=='__main__':run()
