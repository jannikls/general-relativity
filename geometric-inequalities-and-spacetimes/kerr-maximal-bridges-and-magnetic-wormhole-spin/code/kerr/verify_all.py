"""Re-derive equations and test the saved table. Run with python3 -B verify_all.py."""
import csv
from functools import lru_cache
import sympy as s
import derive_kerr_slice as sym
from solve_slice import (plot,TABLE,ROOT,HEADER,SPINS,N,mp,jet,grid,solve_d,radius,
                         rates,residual,quadgrid,basis)

if not __debug__:
    raise RuntimeError('Assertions must be enabled')


def cheb_bound(poly):
    """Exact sup bound. Convert power basis to Chebyshev by Horner, 2tT_j=T_{j-1}+T_{j+1}."""
    den,Z = poly.clear_denoms(convert=True)
    a = [0]
    scale = 1
    for v in Z.all_coeffs():
        new = [0]*(len(a)+1)
        for k,b in enumerate(a):
            new[k+1] += b
            new[abs(k-1)] += b
        scale *= 2
        new[0] += int(v)*scale
        a = new
    return s.Rational(sum(map(abs,a)),scale*den)


@lru_cache(None)
def modes():
    t = sym.t
    return [s.Poly(s.chebyshevt(j,t),t,domain=s.QQ) for j in range(N+1)]


def certificate(a,c):
    """Use only the CSV decimals, exactly. Differentiate C directly."""
    d = 1-s.Rational(a)**2
    t = modes()[1]
    w = sum(b*s.Rational(v) for b,v in zip(modes(),c))
    p = w.diff()
    H = 4*(1-t*t)
    r = 1+w*d
    S = r*r+(1+t)*((1-d)/2)
    B = 1-w*w*d
    C = B-H*p*p*d
    F = C*(S*(H*p.diff()-(2+6*t)*p-w)+r*B+H*p*((1-d)/4))-S*H*p*C.diff()*s.Rational(1,2)
    assert cheb_bound(w-s.Rational(3,4))<s.Rational(1,2)
    assert cheb_bound(1-C)<s.Rational(1,2)
    err = cheb_bound(F)
    assert err<s.Rational(1,10**30), (a,err.evalf())
    return float(err)


def exact_text(rs,vs):
    out=[]
    for k,(u,v) in enumerate(zip(rs,vs)):
        den, num = s.Poly(u,sym.x,domain=s.QQ).clear_denoms(convert=True)
        out.append(f"| {k} | "+", ".join(str(num.nth(2*i)) for i in range(k+1))
                   +f" | {den} | {v} |")
    return '\n'.join(out)


def series_test(rs,vs):
    mp.dps = 96
    q = mp.mpf('1e-13')
    d = 1-q
    c,_ = solve_d(d,15)
    V,_ = rates(d,c,30)
    def errors(val,arr):
        for k,v in enumerate(arr):
            val -= mp.mpf(v)
            yield k,abs(val)
            val /= q
    err = dict(errors(V/(3*mp.pi*mp.sqrt(3)),vs))
    for j in range(-8,9):
        x = s.Rational(j,8)
        for k,e in errors(radius(d,c,mp.mpf(x)),[u.subs(sym.x,x) for u in rs]):
            err[k]=max(err[k],e)
    print('Series extraction, max absolute error by order:',[mp.nstr(e,4) for e in err.values()])
    assert max(err.values())<mp.mpf('1e-12')


def near_test():
    mp.dps = 72
    c,_ = solve_d(mp.zero,56)
    W = [jet(c,b) for _,b in grid(56,1,mp.prec)]
    assert all(mp.mpf('.5')<w<1 and p<0 for w,p,h in W)
    pole,eq = mp.fsum(c),radius(1,c,0)-1
    C1 = 2*mp.pi*(mp.sqrt(2)+mp.asinh(1))
    C3 = 4*mp.pi*mp.fsum(v*(jet(c,b)[0]-x*x)/(2*mp.sqrt(1+x*x))
                         for x,v,b in quadgrid(56,80,mp.prec))
    print('w(pole), w(eq), C1, C3:',*(mp.nstr(v,34) for v in (pole,eq,C1,C3)))
    for z,ref in zip((pole,eq,C1,C3),('0.72401735291024767184748','0.79805091245215053893553',
                                      '14.42359944841409392937547','2.60564929737745789098363')):
        assert abs(z-mp.mpf(ref))<mp.mpf('1e-23')
    for power in (3,6,12,24):
        d = mp.mpf(10)**(-power)
        b,_ = solve_d(d,56)
        V,_ = rates(d,b,80)
        ew = sum(abs(i-j) for i,j in zip(c,b))
        ev = abs((V/mp.sqrt(d)-C1)/d-C3)
        print('d=10^-'+str(power),'w and cubic errors',mp.nstr(ew,5),mp.nstr(ev,5))
        assert ew<3*d and ev<20*d


def table_test():
    mp.dps = 64
    with TABLE.open() as file:
        reader = csv.DictReader(file)
        rows = list(reader)
        assert reader.fieldnames==HEADER and [i['a'] for i in rows]==SPINS
    prev = None
    worst = fine = quad = direct = mp.zero
    for row in rows:
        a = row['a']
        data = [row['w_'+str(i)] for i in range(N+1)]
        worst = max(worst,certificate(a,data))
        c = list(map(mp.mpf,data))
        y = {k:mp.mpf(v) for k,v in row.items()}
        d = 1-y['a']**2
        e = mp.sqrt(d)
        V,slope = rates(d,c,76)
        quad = max(quad,abs(V-y['Vdot'])/V)
        assert abs(slope/y['dVdot_dq']-1)<mp.mpf('1e-28') and slope<0
        assert y['min_sample_C']>mp.mpf('.7') and y['node_residual']<mp.mpf('1e-46')
        assert y['off_grid_residual']<mp.mpf('1e-28')
        radii = [radius(d,c,mp.cospi(mp.mpf(j)/12)) for j in (0,2,3,4,6)]
        for key,z in zip(HEADER[1:10],[e,1-e,1+e,*radii,radii[-1]-radii[0]]):
            assert abs(y[key]-z)<mp.mpf('2e-31'), (a,key)
        if prev is not None:
            assert V<prev[0] and all(u<v for u,v in zip(radii,prev[1]))
            assert all(i<j for i,j in zip(radii,radii[1:]))
        else:
            assert abs(V-3*mp.pi*mp.sqrt(3))<mp.mpf('1e-57')
            assert all(u==mp.mpf('1.5') for u in radii)
        prev = (V,radii)
        for j in range(-18,19):
            x = mp.mpf(j)/18
            P = 1-x*x
            w,u,h = jet(c,basis(2*x*x-1,N))
            r,p,k = 1+d*w,4*x*d*u,d*(4*u+16*x*x*h)
            S,D = r*r+(1-d)*x*x,d-(r-1)**2
            Q = D-P*p*p
            assert Q>0 and 1<r<1+e
            if j in (-18,0,18):
                assert abs(-mp.sqrt(P)*p)<mp.mpf('1e-59')
            if a!='0.00':
                assert r<=(3+mp.sqrt(1+8*d))/4
            # Original x flux derivative, independent of transformed residual
            fx = (P*k-2*x*p+1-r+r*Q/S+P*p*((r*p+(1-d)*x)/S
                  -((1-r)*p+x*p*p-P*p*k)/Q))
            direct = max(direct,abs(fx/d))
        if a in ('0.00','0.20','0.50','0.79','0.90','0.99','0.999','0.999999'):
            b,_ = solve_d(d,54)
            fine = max(fine,mp.fsum(abs(v-z) for v,z in zip(c+[0]*14,b)))
            assert abs(rates(d,b,76)[0]/V-1)<mp.mpf('1e-45')
    print('CSV residual bound, original flux error/d, refinement, relative integral diff:',
          *(mp.nstr(v,6) for v in (worst,direct,fine,quad)))
    assert direct<mp.mpf('1e-27') and fine<mp.mpf('1e-29') and quad<mp.mpf('1e-30')
    assert max(rows,key=lambda y:mp.mpf(y['equator_minus_pole']))['a']=='0.79'
    return rows


def benchmark():
    lines=[]
    mp.dps = 60
    for a in ('0.5','0.9','0.99'):
        z = mp.mpf(a)
        d = 1-z*z
        c,_ = solve_d(d)
        V,_ = rates(d,c)
        def cylinder(r):
            return 2*mp.pi*mp.sqrt(d-(r-1)**2)*(mp.sqrt(r*r+z*z)+r*r*mp.asinh(z/r)/z)
        rf = (3+mp.sqrt(1+8*d))/4
        opt = mp.findroot(lambda r:mp.diff(cylinder,r),(mp.one,rf))
        assert cylinder(rf)<cylinder(opt)<V
        lines.append('| '+a+' | '+' | '.join(mp.nstr(i,13) for i in
                     (rf,opt,cylinder(rf),cylinder(opt),V))+' |')
        print(a,'rf, best constant r, V(rf), V(best), V:',*(mp.nstr(i,16)
              for i in (rf,opt,cylinder(rf),cylinder(opt),V)))


    return '\n'.join(lines)


def selected(rows):
    keys = ('r_pole','r_equator','equator_minus_pole','Vdot')
    return '\n'.join('| '+r['a']+' | '+' | '.join(mp.nstr(mp.mpf(r[k]),16) for k in keys)+' |'
                     for r in rows if r['a'] in ('0.00','0.50','0.79','0.90','0.99','0.999','0.999999'))


def implementation_test():
    F = sym.scaled()
    args = sym.d,sym.t,sym.w,sym.p,sym.h
    got = residual(*args,True)
    H = 4*(1-sym.t**2)
    C = 1-sym.d*(sym.w**2+H*sym.p**2)
    for u,v in zip(got,(F,C,*[F.diff(z) for z in args[2:]])):
        sym.zero(u-v)


def main():
    implementation_test()
    rs,vs = sym.check()
    print('Vacuum, geometry, variations, horizon and exact series passed.')
    print(exact_text(rs,vs))
    series_test(rs,vs)
    near_test()
    rows = table_test()
    assert (ROOT/'growth.svg').read_text()==plot(rows)
    comp = benchmark()
    report = (ROOT/'tables.md').read_text()
    for block in (exact_text(rs,vs),selected(rows),comp):
        assert block in report,block
    print('All checks passed for',len(rows),'spin values.')


if __name__ == '__main__':
    main()
