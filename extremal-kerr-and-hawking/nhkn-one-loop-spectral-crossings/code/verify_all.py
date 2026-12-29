"""Offline verification. Add --replay to rebuild both C++ executables."""
import argparse, hashlib, os, re, subprocess, sys
from fractions import Fraction
from pathlib import Path
if not __debug__: raise RuntimeError("Run with Python assertions enabled")
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
                  GRPROOF_LOCAL_MAX_THREADS="2",PYTHONDONTWRITEBYTECODE="1")
sys.dont_write_bytecode=True
root=Path(__file__).resolve().parent
os.chdir(root)
build=root/'.build'
from evaluate import arb, evaluate
from spectrum import operator

def need(cond,msg):
    if not cond: raise RuntimeError(msg)

def integrity():
    rows=Path("SHA256SUMS").read_text().splitlines()
    for row in rows:
        digest,name=row.split("  ",1)
        p=Path(name)
        need(not p.is_absolute() and ".." not in p.parts and not p.is_symlink(),name)
        need(hashlib.sha256(p.read_bytes()).hexdigest()==digest,name)
    print("PASS",len(rows),"companion file hashes")

def readball(word):
    match=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-44',word)
    need(match,'decimal format')
    a,b=map(int,match.groups())
    need(0<=b-a<=2,'enclosure width')
    return arb(a+b,b-a)/(2*10**44)

def mathematical(data):
    from flint import ctx
    ctx.prec=512
    arcs,cuts,samples={},{},{}
    for line in data.decode().splitlines():
        p=line.split()
        kind=p.pop(0)
        dest,n,length={'arc':(arcs,1,12),'sample':(samples,2,4),'cut':(cuts,3,4)}[kind]
        key=tuple(map(int,p[:n]))
        need(len(p)==n+length and key not in dest,'repeated or malformed row')
        dest[key]=list(map(readball,p[n:]))
    need(set(arcs)=={(i,) for i in range(129)},'angle coverage')
    need(set(samples)=={(i,m) for i in range(1,65) for m in (1,2,3)},'sample coverage')
    expected={(m,0,h) for m in range(1,34) for h in (0,1,9) if h!=9 or m>=3}
    need(set(cuts)==expected|{(2,1,h) for h in (0,1,9)},'crossing coverage')
    for (i,),row in sorted(arcs.items()):
        f=Fraction(i,128)
        eq=evaluate(f,Fraction(0))
        pole=evaluate(f,Fraction(1))
        names='a q local area Tq Teq c_tensor B_over_m w pole lift q_b'.split()
        for v,name in zip(row,names,strict=True):
            need(v.overlaps(pole['w'] if name=='pole' else eq[name]),('arb replay',i,name))
        if i:
            prev=arcs[i-1,]
            need(row[2]>prev[2] and row[3]>prev[3] and row[4]<prev[4],'arc ordering')
        det=eq['HJJ']*eq['HQQ']-eq['HJQ']**2
        z=eq['a']**2
        need(det.overlaps(z*(z-3)/(1+z)**4),'Hessian identity')
    for (m,j,h),(t,a,q,chi) in cuts.items():
        need(0<t<arb('0.5') and (a*a+q*q).contains(1),'critical parameters')
        need((t*(1+a*a)).overlaps(a*a) and chi.sin().overlaps(a),'critical angle')
        if m>=2 and j==0:
            need(t<arb('0.2'),'threshold above continuum limit')
            if h!=0:need(t<cuts[m,j,0][0],'ordering of thresholds')
    need(all(cuts[2,0,0][0]<cuts[m,0,0][0] for m in range(1,34) if m!=2),'BF order')
    for (i,m),(D,mu,re_part,im_part) in samples.items():
        need((D-mu).contains(arb('0.25')),'mass convention')
        need(((re_part-arb('0.5'))**2-im_part**2).overlaps(D),'indicial powers')
        need((D<0 and re_part.contains(arb('0.5')) and im_part>0) or
             (D>0 and im_part.contains(0) and re_part>arb('0.5')),'branch')
    # Rebuild matrices with additional multiplets. Test each printed *decimal*
    # bracket directly at both outer edges, independently of native bisection.
    ctx.prec=640
    def edges(word):
        return [arb(int(k))/10**44 for k in word[1:].split(']')[0].split(',')]
    for line in data.decode().splitlines():
        p=line.split()
        if p[0]=='arc':continue
        if p[0]=='cut':
            m,j,h=map(int,p[1:4])
            v=arb(h)/4
            results=[operator(m,t,60)(v) for t in edges(p[4])]
            need(results==[j,j+1],('critical level',m,j,h,results))
        else:
            i,m=map(int,p[1:3])
            count=operator(m,arb(i)/128,44)
            need([count(v) for v in edges(p[3])]==[0,1],('sample',i,m))
    print('PASS all 584 spectral endpoints, independent larger band matrices')
    print('PASS 129 arc evaluations including pole and equator, 100 crossing brackets, 192 radiative samples')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",action="store_true")
    a=parser.parse_args()
    integrity()
    data=Path("certificate.txt").read_bytes()
    need(hashlib.sha256(data).hexdigest()=="0e9f213eac7697c4a391848c910c2c21bf99f95c6c352d8bcc6c6da2c14eea72","reference data")
    mathematical(data)
    from dirac import roots
    from certificate import verify
    from analysis_checks import identities,attacks
    from bundle import heat
    from geometry import geometry
    from thermal import thermal
    identities()
    primary,record=roots()
    need(record==Path("crossings.tsv").read_text(),"high-precision crossing certificate")
    from values import values
    need(values()==Path("short.tsv").read_text(),"rounded crossing table")
    print("PASS exact rounding cells for 68 and 16 decimal places, bounds and area coefficients")
    attacks(primary)
    verify(data,primary)
    geometry()
    heat()
    thermal()
    raw=subprocess.check_output([sys.executable,"-B","nhkn_1loop_raw.py"])
    need(raw==Path("symbolic.txt").read_bytes(),"symbolic transcript")
    print(raw.decode(),end="")
    if a.replay:
        build.mkdir(exist_ok=True)
        subprocess.run(['sh','build.sh'],check=True)
        for exe in ('release','sanitize'):
            cap=int(os.environ.get('GRPROOF_LOCAL_MAX_THREADS','8'))
            need(cap>0,'nonpositive thread cap')
            if cap<8:
                out=b''.join(subprocess.check_output([build/exe,str(i)]) for i in range(32))
            else:
                out=subprocess.check_output([build/exe])
            need(out==data,'native replay '+exe)
            print('PASS',exe,'32 serial shards',len(out),'bytes',hashlib.sha256(out).hexdigest())
        print('PASS symbolic and two native replays')

    print("PASS offline verification")
if __name__=="__main__":main()
