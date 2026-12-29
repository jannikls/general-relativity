"""Small, offline, standard-library reductions of the archived proof and traces."""
if not __debug__: raise SystemExit("Use unoptimized Python")
__author__ = "Jannik Schilling"
from decimal import Decimal as D, localcontext
import csv,io,math
from pathlib import Path

def check(ok,why):
    if not ok: raise ArithmeticError(why)

def catalog():
    modes={}
    ordered={}
    diagonal={}
    with localcontext() as ctx:
        ctx.prec=96
        tol=D('1e-46')
        def small(x):return abs(x)<tol
        for line in Path('cert.txt').read_text().splitlines():
            kind,*fields=line.split()
            n=2 if kind=='D' else 3
            key=tuple(map(int,fields[:n]))
            vals=tuple(map(D,fields[n:]))
            check(all(x.is_finite() and x.as_tuple().exponent==-50 for x in vals),'precision')
            dest={'D':diagonal,'B':ordered,'W':modes}[kind]
            check(key not in dest,'repeated key')
            dest[key]=vals
        pairs=[(l,m) for l in range(2,7) for m in range(l+1)]
        check(set(diagonal)==set(pairs),'degree coverage')
        check(set(ordered)=={(m,l,j) for l,m in pairs for j in range(max(m,2),7)},'ordered pairs')
        check(set(modes)=={(l,m,s) for l in range(2,7) for m in range(-l,l+1) for s in (-2,2)},'signed modes')
        candidates={}
        for ln in Path('witness.txt').read_text().splitlines():
            m,l,x=ln.split()
            check((int(l),int(m)) not in candidates,'duplicate root')
            candidates[int(l),int(m)]=D(x)
        check(set(candidates)==set(pairs),'witness keys')
        for (l,m,s),(A,d,h,b,p,ang,rad,x,y) in modes.items():
            E=A+s*(s+1)
            check(small(E-candidates[l,abs(m)]) and small(d+E-D(7*m*m-1)/4),'eigenvalue')
            check(small(h+p+s) and small((h-D('.5'))**2-b**2+d) and b>=0 and h>=D('.5'),'weight')
            a,b=modes[l,m,-s][-2:]
            check(small(x*a-y*b-1) and small(x*b+y*a) and small(rad*rad-ang*ang-36*m*m),'radial factors')
        for (m,l,j),(x,y,z) in ordered.items():
            a,b,c=ordered[m,j,l]
            check((x,y,z)==(((-1)**(l+j))*a,(-1)**(l+j+1)*b,c),'reflection')
            check(small(x*x+y*y-z*z) and z>0,'nonzero magnitude')
        out=io.StringIO()
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['ell','m','B','abs_B_over_abs_axis','delta_squared','weight','above_asymptotic_ratio'])
        for l,m in pairs:
            B,ratio=diagonal[l,m]
            check(ordered[m,l,l]==(B,D(0),abs(B)) and small(ratio-abs(B/diagonal[l,0][0])),'ratio')
            d=modes[l,m,-2][1]
            check(d!=0,'transition')
            writer.writerow([l,m,format(B,'f'),format(ratio,'f'),format(d,'f'),
                          'principal' if d>0 else 'supplementary',int(D(m)/l>D('0.74398033'))])
    return out.getvalue()

def trace(host,i):
    with open(f'traces/{host}{i}.csv') as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]

def field(r,name):
    return complex(r[name+'re'],r[name+'im'])

def completed(rows,r):
    return field(r,'H')+field(r,'C')-field(rows[0],'C')

def diagnostics(rows):
    end=rows[-1]
    def norm(key):return math.sqrt(sum(r[key]**2 for r in rows))
    def ratio(a,b):return norm(a)/norm(b)
    def integrate(f):
        return rows[1]['v']/3*sum(f(r)*(1 if j in (0,len(rows)-1) else 4 if j%2 else 2)
                                   for j,r in enumerate(rows))
    return dict(H=field(end,'H'),comp=completed(rows,end),focus=end['focus'],
                directGap=abs(field(end,'C')-field(end,'direct')),
                maxGap=max(abs(field(r,'C')-field(r,'direct')) for r in rows),
                area=integrate(lambda r:r['v']*r['shear']**2),
                shearGap=abs(integrate(lambda r:r['shear']**2)-end['focus']),
                decimated=abs(integrate(lambda r:field(r,'S'))-field(end,'H')),
                balance=max(abs(field(r,'H')-field(r,'I')) for r in rows),
                curvature=ratio('errorH','curvH'),bulk=ratio('errorBulk','curvBulk'),
                bianchi=ratio('bianchiH','curvH'),
                maxRatio=max(r['Fr2']/r['Fr1'] for r in rows if 4<=r['v']<=10))
if __name__=='__main__':
    Path('catalog.csv').write_text(catalog())
    for i in range(3):
        for h in ('hostA','hostB'):
            if Path(f'traces/{h}{i}.csv').exists():
                rows=trace(h,i)
                print(h,i,diagnostics(rows))
