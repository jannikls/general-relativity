"""Standard library assembly from package root. Use -B without optimization."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from fractions import Fraction as F
import sys,hashlib,math
from pathlib import Path
from worker_history import worker_ok
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def lines(p):return p.read_text().splitlines()
def tab(d,n):return [list(map(F,l.split())) for l in lines(d/(n+'.txt'))]
def nano(x):
    assert x.denominator==1 and x>=0
    return int(x)
def net(r,n):return r[2]-sum(r[3:7])-n*sum(r[7:9])
def parse(path,b):
    d=path/str(b)
    G,D,M=[tab(d,n) for n in ('credit','negative','charges')]
    assert len(G)==len(D)==65 and len(M)==170
    assert len(lines(d/'jobs.txt'))==len(lines(d/'gain.txt'))==10010
    for A,B,count in [('ang','angx',747),('excA','excB',733)]:
        assert len(lines(d/(A+'0.txt')))+len(lines(d/(B+'0.txt')))==count
    for j in ('1','-1','2','-2'):
        t=lines(d/('l'+j+'.txt'))
        assert len(t)==600 and all(int(v.split()[0])==k and len(v.split())%2==0 for k,v in enumerate(t))
    for f,n in [('matter',5005),('extra',143),('weyl',3850)]:
        data=lines(d/(f+'.txt'))
        assert len(data)==n+1 and data[0].split()[2:]==['bits',str(b),'workers','2']
        assert all(len(v.split())==8 for v in data[1:])
    for f,n in [('ray',226080),('small',7536),('wray',7536)]:
        assert lines(d/(f+'.txt'))[0].startswith(f'boxes {n} undecided 0 smallest ratio [0.')
    low=[];extra=[]
    def pair(z,k,s,l,r):
        assert z[:4]==[k,l,r,s] and len(z)==7 and z[4]+z[5]==z[6]
        return z[4:6]
    for i,(g,d) in enumerate(zip(G,D)):
        l=F(i,200);r=F(i+1,200) if i<64 else F(12,37)
        assert len(g)==len(d)==6 and g[:3]==d[:3]==[i,l,r]
        assert g[3]==d[3] and 0<g[3]<=154 and 0<=g[4]-g[5]<=1
        w=pair(M[2*i],i,1,l,r);p=pair(M[2*i+1],i,2,l,r)
        low.append(tuple(map(nano,[l*7400,r*7400,min(g[4:]),*d[4:],*p,*w])))
    for j in range(40):
        l=F(64+j,200);r=F(65+j,200);w=pair(M[130+j],65+j,1,l,r)
        extra.append(tuple(map(nano,[l*7400,r*7400,0,0,0,0,0,*w])))
    print(path.name,b,'used',sum(x[3] for x in G),'minima',*[min(net(r,n) for r in low) for n in (1,3,5)])
    return low+extra
def fingerprint(path):
    files={}
    for l in lines(path/'worker.sha256'):
        h,n=l.split();files[n]=h
    req='ang.py boxes.py credit.py negative.py spin2.py tailc.py exc.py levels.py prefix.py charges.py ball.hpp ctr.hpp kernel.hpp base.hpp jbox.hpp dbox.hpp gain.cpp matter.cpp weyl.cpp extra.cpp ray.cpp small.cpp wray.cpp env.sh gravity.sh contour.sh waves.sh levels.sh credit.sh four.sh negative.sh'
    for name in ['src/'+k for k in req.split()]+['data/gravity/'+k+'.txt' for k in ('rates','ratesb')]:
        assert worker_ok(name,files[name]),(path,name)
    for n in 'gravity contour waves levels credit four negative'.split():
        log=lines(path/(n+'.log'))
        assert log[-1]==n.upper()+'_OK' and all('unusable' not in l for l in log)
def verify(out):
    assert len(out)==105
    for rows,l,r in [(out[:65],0,2400),(out[65:],2368,3848)]:
        assert rows[0][0]==l and rows[-1][1]==r
        assert all(x[0]<x[1] for x in rows) and all(x[1]==y[0] for x,y in zip(rows,rows[1:]))
    for i,r in enumerate(out[:65]):
        assert net(r,5)>0
    for cutoff,cap in [(0,148000000),(3256,80000000)]:
        ratio,j=max((F(sum(r[7:])*7400**5,r[0]**3*(7400**2+r[0]**2)),j) for j,r in enumerate(out[65:]) if r[1]>cutoff)
        print('W price',cap,'peak',ratio,'at extension',j)
        assert ratio<=cap
    print('critical rows',*[min((net(r,n),i) for i,r in enumerate(out[:65])) for n in range(7)])
def formatted(out):
    a=out[:65];b=out[65:]
    def rows(name,rs):
        return 'def '+name+' : List Row := [\n'+',\n'.join('  ⟨'+', '.join(map(str,r))+'⟩' for r in rs)+']\n'
    s='import PoleBudget\nnamespace Polar\n'+rows('lowRows',a)+rows('extraRows',b)
    for n in (0,1,3,5):
        val,j=min((net(r,n),i) for i,r in enumerate(a))
        s+=f'def f{n} : ℕ := {val}\n'
    yield 'lean/PoleTable.lean',s+'end Polar\n'
    csv='i,left,right,gain,gPlus,gMinus,pPlus,pMinus,wPlus,wMinus,C0,C1,C3,C5\n'
    for i,r in enumerate(a):csv+=','.join(map(str,[i,F(r[0],7400),F(r[1],7400),*r[2:],*[net(r,n) for n in (0,1,3,5)]]))+'\n'
    yield 'data/cover.csv',csv
    yield 'data/weyl.csv','j,left,right,wPlus,wMinus,priceNano\n'+''.join(','.join(map(str,[j,F(r[0],7400),F(r[1],7400),*r[7:],math.ceil(F(sum(r[7:])*7400**5,r[0]**3*(7400**2+r[0]**2)))]))+'\n' for j,r in enumerate(b))
    md="""# Closed spin cells at both poles

All budget entries are integers in units of 10⁻⁹ after multiplication by the pole scale. The columns G−, P− and W− include both signed azimuths. Subtract G−, P− and n copies of W− from the credited gravity. The leftmost cell uses zero only for bounding the parameters. The physical domain starts at positive spin.

[Signed components](data/cover.csv) · [Lean rows](lean/PoleTable.lean) · [Assembly proof](README.md)

| i | Left | Right | Credit | G− | P− | W− | N₁ | N₃ | N₅ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
"""
    for i,r in enumerate(a):
        md+='| '+' | '.join(map(str,[i,F(r[0],7400),F(r[1],7400),r[2],sum(r[3:5]),sum(r[5:7]),sum(r[7:]),*[net(r,n) for n in (1,3,5)]]))+' |\n'
    md+="""
## Additional Weyl bounds

The [supplement](data/weyl.csv) covers [8/25, 13/25] with 40 cells. The last column below is an **unscaled** upper bound on the loss from one Weyl field in billionths, using the lower scale x³(1+x²) at the left endpoint. The first 24 rows need at most 148000000 and the last 16 at most 80000000.

| j | Left | Right | W− scaled | W− unscaled |
|---:|---:|---:|---:|---:|
"""
    for j,r in enumerate(b):
        md+='| '+' | '.join(map(str,[j,F(r[0],7400),F(r[1],7400),sum(r[7:]),math.ceil(F(sum(r[7:])*7400**5,r[0]**3*(7400**2+r[0]**2)))]))+' |\n'
    yield 'COVER_TABLE.md',md
def main():
    runs=[]
    for host in (['arm'] if '--pilot' in sys.argv else ['arm','linuxA','linuxB']):
        path=Path('logs')/host
        fingerprint(path)
        for b in (256,512):runs.append(parse(path,b))
    out=[]
    for i,rs in enumerate(zip(*runs)):
        assert all(z[:2]==rs[0][:2] for z in rs)
        out.append(tuple((min if j==2 else max)(vals) for j,vals in enumerate(zip(*rs))))
    print('distinct signed ledgers',len(set(map(tuple,runs))))
    for n in ['matter','extra','weyl','jobs','gain','credit','charges','negative']:
        print('distinct',n,len(set(sha(f) for f in Path('logs').glob('*/*/'+n+'.txt'))))
    verify(out)
    for name,content in formatted(out):
        if '--emit' in sys.argv:Path(name).write_text(content)
        else:assert Path(name).read_text()==content,name
    print('ASSEMBLY_OK',len(runs))
if __name__=='__main__':main()
