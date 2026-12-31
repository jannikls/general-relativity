"""Integer and rational checks for the path, entry and open cell."""
from fractions import Fraction as Q
import os,sys
from pathlib import Path
sys.dont_write_bytecode=True
os.chdir(Path(__file__).resolve().parent)
from cert.rational import fields,ratio,run
def intersect(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])
def check_mean(g,b,u,power=1):
    assert ratio(g,b[0])[0]**power<=u[1] and u[0]<=ratio(g,b[1])[1]**power
def assess(lines):
    def group(tag):return [fields(l) for l in lines if l.startswith(tag+' ')]
    assert len(group('slide'))==4
    for r in group('slide'):assert r['error'][0]<=0<=r['error'][1]<=Q(1,10**60)
    start=[i for i,l in enumerate(lines) if l.startswith('start ')]
    stop=[i for i,l in enumerate(lines) if l.startswith('stop ')]
    assert len(start)==len(stop)==8
    for j,(s,e) in enumerate(zip(start,stop)):
        p=fields(lines[s])
        g=1-j%2
        assert lines[s].split()[1]==str(g)
        if g:m=p['u']
        else:assert m==p['u']
        check_mean(g,p['b'],m)
        check_mean(1,[Q('.8232')]*2,p['cut'])
        row=[fields(l) for l in lines[s+1:e]]
        check_mean(g,[4*x for x in p['b']],row[0]['c1'],4)
        hit=[6,9,13,21][j//2] if g else 0
        center=[8,11,14,22][j//2] if g else 0
        assert lines[e]==f'stop {g} fundamental={hit} center={center} allWilson={hit}'
        assert len(row)==(center or 24)
        for k,r in enumerate(row,1):
            assert lines[s+k].startswith('step '+str(k)+' ')
            assert (r['c1'][1]<p['cut'][0] if hit and k>=hit else r['c1'][0]>p['cut'][1])
            assert r['scalar'][0]>1 and r['tail'][1]<=Q(1,10**24)
            if k==center:assert 5*r['odd'][1]+r['even'][1]+6*r['tail'][1]<1
            else:assert 5*r['odd'][0]+r['even'][0]>1
    print('Equal-u, step one, threshold and full-density tests OK')
    assert len(group('planar'))==6
    for f in group('planar'):assert f['d'][0]<=0<=f['d'][1] and f['p'][0]>0
    assert len(group('tiny'))==len(group('exact4'))==len(group('gauss'))==4
    for b,f,r in zip(group('tiny'),group('exact4'),group('gauss')):
        assert 1<b['aLo'][0]<b['aHi'][0]<Q('1.01')
        assert f['minusD'][0]>0 and r['integral'][0]>0 and intersect(f['minusD'],r['integral'])
    path=group('path')
    assert len(path)==20
    for i,f in enumerate(path):
        R=f['R']
        assert 0<R[0]<R[1]<1
        if i%5<4:assert f['B'][0]>0 and f['qB'][0]>0
    ret=group('retained')
    assert len(ret)==8
    for i,f in enumerate(ret):
        assert f['dlogx'][1]<0
        if i%4==2:assert f['B']==(0,0)
        else:assert f['B'][1]<0
        if i%4<2:
            end=path[(i//4*2+i%4)*5+4]
            assert intersect(end['R'],f['R']) and intersect(end['B'],f['B'])
    assert len(group('transfer'))==6
    for i,f in enumerate(group('transfer')):
        assert (f['minusDmin'][0]>0)==(i<4)
        assert f['aMax'][1]<4 and f['pFmin'][0]>0
    r,=group('rates')
    assert r['su'][1]<1 and r['u1'][1]<1 and r['fail'][0]>1
    assert len(group('cell'))==18
    for f in group('cell'):
        assert f['lambda'][0]>1 and 0<f['ratio'][0]<f['ratio'][1]<1
        assert Q('.05')<f['eps1'][0]<f['eps1'][1]<f['eps0'][0]
    z,=group('coupled')
    assert z['multiplier'][0]>Q('.1598') and z['guarantee'][0]>Q('.071')
    z,=group('gain')
    assert z['minimizer'][0]>z['mean'][1]>1
    assert len(group('weak'))==5 and len(group('saddle'))==18
    for i,f in enumerate(group('weak')):
        assert (f['signed'][1]<0 if i==0 else f['signed'][0]>0)
        if i<3:
            h=group('saddle')[i*6:(i+1)*6]
            assert h[0]['B'][0]<=Q(27,64)<=h[0]['B'][1]
            assert (h[-1]['B'][1]<0 if i==0 else h[-1]['B'][0]>0)
            if i==0:assert f['Q'][0]-h[-1]['ratio'][1]>Q('.0009')
    assert len(group('match'))==len(group('maxwell 2'))==5
    for r,s in zip(group('match'),group('maxwell 2')):
        check_mean(0,r['circle'],r['u'])
        check_mean(1,r['SU'],r['u'])
        assert s['minusD'][0]>0 and s['B'][0]>0
    print('Endpoint, quadrature, relative curvature, amplification and saddle checks OK')
    run()
if __name__=="__main__":
    assert __debug__
    assess(Path("logs/arb512.log").read_text().splitlines())
