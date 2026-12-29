"""Cross-check derivatives, boundary conventions and output claims."""
if not __debug__: raise RuntimeError("Run without -O")
from kerr_3freq import orbit,differential,mp
from precise import setup,arb,real,jac,freq
from hunt_triple import SPIN
from math import factorial
import csv

def data(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

def contour(name):
    # Independent implicit differentiation by finite differences on the
    # actual fixed-(Or,Ot) curve. No Jet derivatives in these solves.
    a=mp.mpf(SPIN)
    row=data(name)[0]
    y=mp.matrix([real(arb(row[k])) for k in ('p','e','x')])
    start=freq(a,y)
    h=mp.mpf('1e-8')
    samples=[]
    for i in range(-4,5):
        z=y.copy()
        z[1]+=i*h
        for _ in range(7):
            J=jac(a,z)
            M=mp.matrix([[J[j,0],J[j,2]] for j in [0,1]])
            d=mp.lu_solve(M,(start-freq(a,z))[:2])
            z[0]+=d[0]
            z[2]+=d[1]
        f=mp.matrix(orbit(a,*z)[0])-start
        assert mp.norm(f[:2])<mp.mpf('1e-74')
        samples.append(f[2])
    coef=mp.lu_solve(mp.matrix([[i**j for j in range(9)] for i in range(-4,5)]),mp.matrix(samples))
    derivatives=[coef[i]*factorial(i)/h**i for i in range(5)]
    order=3 if name=='cusp' else 4
    expected=real(arb(row['bend'])/arb(row['minor'])) if order==3 else real(arb(row['fourth']))
    print(name,[float(x) for x in derivatives[1:order+1]])
    assert max(map(abs,derivatives[1:order]))<mp.mpf('1e-23')
    assert abs(derivatives[order]-expected)<mp.mpf('1e-18')
    _,j,v,w=differential(SPIN,*[arb(row[k]) for k in ('p','e','x')])
    assert j.contains(0) and w.contains(0)

def run():
    setup(100)
    for name in ('cusp','swallowtail'):contour(name)
    for row in data('orbits'):
        y=mp.matrix([mp.mpf(row[k]) for k in ('p','e','x')])
        a=mp.mpf(SPIN)
        H=jac(a,y,3)
        for i in (0,1):
            M,j,v,w=differential(SPIN,*[row[k] for k in ('p','e','x')],mino=bool(i))
            ref=jac(a,y,i)*H**-1
            assert not j.contains(0)
            assert max(abs(real(M[k,l])/ref[k,l]-1) for k in range(3) for l in range(3))<mp.mpf('1e-45')
    for sign in (-1,1):
        for x in ('.1','.5','.9'):
            o,u,*_=orbit(0,9,'.3',sign*mp.mpf(x))
            ref=orbit(0,9,'.3',sign)
            for i,f in enumerate((o,u)):
                assert abs(f[2]-sign*f[1])<mp.mpf('1e-95')
                assert mp.norm(mp.matrix(f)-mp.matrix(ref[i]))<mp.mpf('1e-95')
        a=mp.mpf('.99999')
        for x in ('.00001','.5','.99999'):
            o,u,g,c,r=orbit(a,12,'.3',sign*mp.mpf(x))
            assert o[2]*sign>0 and u[2]*sign>0 and r[1]>r[2]
        r=mp.mpf(12)
        circ=orbit(a,r,0,sign)[0]
        assert abs(circ[2]-sign/(r**mp.mpf('1.5')+sign*a))<mp.mpf('1e-95')
    survey=data('survey')
    assert len(survey)*33==201894 and len(data('candidates'))==2821
    assert max(int(t['sign_changes']) for t in survey)==1
    folds=data('folds')
    assert len(folds)==1061 and len({r['a'] for r in folds})==19
    assert all(arb(r['detUpex'])>0 for r in folds)
    assert all(float(r['max_relative_error'])<2e-50 for r in data('integration'))
    assert len(data('integration'))==14
    assert all(float(r['max_relative_error'])<2e-54 for r in data('integration') if r['id'].startswith('K'))
    assert all(float(r['max_drift'])<3e-56 for r in data('integration'))
    assert max(float(r['relative_error']) for r in data('wbs'))<3.1e-13
    assert len(survey)==6118
    for name,key,expected in [('cusp','bend','22.18919'),('swallowtail','fourth','-7.97533')]:
        assert abs(arb(data(name)[0][key])-arb(expected))<arb('5e-6')
    print('Checks passed')
if __name__=='__main__':run()
