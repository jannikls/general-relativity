"""Kerr final cylinder. Run directly to regenerate kerr_bridge_table.csv.
Only mpmath and the standard library are required. Pass decimal strings for a.
"""
import csv
from functools import lru_cache

from pathlib import Path
from mpmath import mp

ROOT = Path(__file__).resolve().parent
TABLE = ROOT / 'kerr_bridge_table.csv'
N, DPS, NG = 40, 60, 56
SPINS = [f'{i/100:.2f}' for i in range(100)] + [
    '0.995','0.999','0.9995','0.9999','0.99995','0.99999','0.999995','0.999999']
HEADER = ['a','epsilon','r_minus','r_plus','r_pole','r_pi_6','r_pi_4',
          'r_pi_3','r_equator','equator_minus_pole','Vdot','dVdot_dq',
          'min_sample_C','node_residual','off_grid_residual'] + [f'w_{i}' for i in range(N+1)]


def basis(t, n):
    """T_k(t) and its first two derivatives, t = cos(2 theta)."""
    T, D, E = [mp.one, t], [mp.zero, mp.one], [mp.zero, mp.zero]
    for j in range(1, n):
        E.append(4*D[j] + 2*t*E[j] - E[j-1])
        D.append(2*T[j] + 2*t*D[j] - D[j-1])
        T.append(2*t*T[j] - T[j-1])
    return T, D, E


@lru_cache(None)
def grid(n, offset, prec):
    ts = [mp.cospi((mp.mpf(i)+mp.mpf(offset)/2)/n) for i in range(n+1-offset)]
    return [(t,basis(t,n)) for t in ts]


def jet(c, b):
    return tuple(mp.fdot(c,row) for row in b)


def residual(d,t,w,p,h,jac=False):
    """Polynomial form of the Euler equation divided by d^2 in r variables."""
    q = 1-d
    H = 4*(1-t*t)
    r = 1+d*w
    S = r*r+q*(1+t)/2
    B = 1-d*w*w
    C = B-d*H*p*p
    L = H*h-(2+6*t)*p-w
    I = S*L+r*B+q*H*p/4
    K = w-4*t*p+H*h
    F = C*I + S*d*H*p*p*K
    if not jac:
        return F,C
    fw = -2*d*w*I+C*(2*d*r*L-S+d*B-2*d*r*w)+d*H*p*p*(2*d*r*K+S)
    fp = -2*d*H*p*I+C*(-S*(2+6*t)+q*H/4)+S*d*H*(2*p*K-4*t*p*p)
    fh = S*H*B
    return F,C,fw,fp,fh


def solve_d(d, n=N, tol=None):
    """d=1-a^2. d=0 directly solves the limiting linear equation."""
    assert 0 <= d <= 1
    tol = tol or mp.power(10,12-mp.dps)
    g = grid(n,0,mp.prec)
    c = [2/(1+mp.sqrt(1+8*d))]+[mp.zero]*n
    for _ in range(12):
        rows = [residual(d,t,*jet(c,b),True) for t,b in g]
        err = max(abs(row[0]) for row in rows)
        assert min(row[1] for row in rows)>0
        if err<tol:
            return c,err
        J = [[w*T+p*D+h*E for T,D,E in zip(*b)]
             for (_,b),(_,_,w,p,h) in zip(g,rows)]
        dc = mp.lu_solve(J,[-row[0] for row in rows])
        c = [v+z for v,z in zip(c,dc)]
    raise ArithmeticError('Newton did not converge')


def radius(d,c,x):
    return 1+d*mp.fdot(c,basis(2*x*x-1,len(c)-1)[0])


@lru_cache(None)
def quadgrid(n,ng,prec):
    xs,ws = mp.gauss_quadrature(ng,'legendre')
    return [((x+1)/2,v/2,basis((x+1)**2/2-1,n)) for x,v in zip(xs,ws)]


def rates(d,c,ng=NG):
    volume, slope = [], []
    for x,v,b in quadgrid(len(c)-1,ng,mp.prec):
        w,p,_ = jet(c,b)
        S = (1+d*w)**2+(1-d)*x*x
        C = 1-d*(w*w+16*x*x*(1-x*x)*p*p)
        A = mp.sqrt(S*C)
        volume.append(v*A)
        slope.append(v*(d*C*x*x-S)/A)
    return 4*mp.pi*mp.sqrt(d)*mp.fsum(volume),2*mp.pi*mp.fsum(slope)/mp.sqrt(d)


def sample(a):
    mp.dps = DPS
    d = 1-mp.mpf(a)**2
    e = mp.sqrt(d)
    c,err = solve_d(d)
    off = mp.zero
    low = mp.one
    for offset in (0,1):
        for t,b in grid(N,offset,mp.prec):
            w,p,h = jet(c,b)
            f,C = residual(d,t,w,p,h)
            assert 0<w<1 and 1-e<1+d*w<1+e
            if a!='0.00':
                assert p<0
            low = min(low,C)
            off = max(off,abs(f))
    assert off<mp.mpf('1e-25') and low>mp.mpf('.7'),(a,off,low)
    radii = [radius(d,c,mp.cospi(mp.mpf(i)/12)) for i in (0,2,3,4,6)]
    V,s = rates(d,c)
    assert s<0
    values = [e,1-e,1+e,*radii,radii[-1]-radii[0],V,s,low,err,off,*c]
    return [a]+[mp.nstr(v,32) for v in values]


def generate():
    rows = [sample(a) for a in SPINS]
    with TABLE.open('w',newline='') as file:
        csv.writer(file,lineterminator='\n').writerows([HEADER]+rows)
    (ROOT/'growth.svg').write_text(plot([dict(zip(HEADER,r)) for r in rows]))
    print('Wrote',len(rows),'spins to',TABLE.name)




def plot(rows):
    """Two overview panels, plotted from the released table with no GUI dependencies."""
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="335" viewBox="0 0 1000 335">',
           '<title>Full growth rate and equator minus pole radius versus Kerr spin</title>',
           '<rect width="100%" height="100%" fill="#fafbfc"/>',
           '<g font-family="system-ui,sans-serif" fill="#16293a" font-size="15">']
    for left,title,key,top,color,ticks in [
        (66,'Bridge growth per unit T','Vdot',18,'#14305c',[0,4,8,12,16]),
        (566,'Equator minus pole radius','equator_minus_pole',.012,'#8c2d19',[0,.003,.006,.009,.012])]:
        svg.append(f'<text x="{left}" y="34" font-size="20" font-weight="600">{title}</text>')
        def point(x,y):
            return left+395*x,265-200*y/top
        for y in ticks:
            _,v = point(0,y)
            svg.extend([f'<path d="M {left} {v}h395" stroke="#cfdae2"/>',
                        f'<text x="{left-9}" y="{v+5}" text-anchor="end">{y}</text>'])
        for x in (0,.25,.5,.75,1):
            u,_ = point(x,0)
            svg.append(f'<text x="{u}" y="289" text-anchor="middle">{x}</text>')
        svg.append(f'<text x="{left+197}" y="318" text-anchor="middle">Spin a</text>')
        pts = [point(float(r['a']),float(r[key])) for r in rows]
        points = ' '.join(f'{u:.4f},{v:.4f}' for u,v in pts)
        svg.append(f'<polyline points="{points}" stroke="{color}" stroke-width="3" fill="none"/>')
        if key=='equator_minus_pole':
            u,v = min(pts,key=lambda pair:pair[1])
            svg.extend([f'<circle cx="{u}" cy="{v}" r="5" fill="{color}"/>',
                        f'<text x="{u-10}" y="{v-10}" text-anchor="end" fill="{color}">a = 0.79</text>'])
    return '\n'.join(svg+['</g></svg>',''])


if __name__ == '__main__':
    generate()
