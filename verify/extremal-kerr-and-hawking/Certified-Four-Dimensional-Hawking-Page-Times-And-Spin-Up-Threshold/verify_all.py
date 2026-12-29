"""Offline verification of paired job outputs and rational reaggregation."""
import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
import hashlib, json, math, os, re, subprocess, zlib
from fractions import Fraction as Q
from pathlib import Path
from decimal import Decimal as D, localcontext

ROOT=Path(__file__).resolve().parent
SPINS=(0,1,2,4)
def require(cond,reason):
    if not cond: raise ValueError(reason)
def sha(b): return hashlib.sha256(b).hexdigest()
def inventory():
    files=sorted(ROOT.rglob('*'))
    require(not any(p.is_symlink() for p in files),'symbolic link')
    return ''.join(f'{sha(p.read_bytes())}  {p.relative_to(ROOT).as_posix()}\n'
                   for p in files if p.is_file() and p!=ROOT/'SHA256SUMS')
def boxes(s):
    out=[(Q(int(a),10**int(n)),Q(int(b),10**int(n))) for a,b,n in
         re.findall(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s)]
    require(out and all(l<=r for l,r in out),'interval order')
    return out
def raw_panels():
    obj=zlib.decompressobj()
    raw=obj.decompress((ROOT/'panels.zlib').read_bytes())+obj.flush()
    require(obj.eof and not obj.unused_data,'zlib boundaries')
    rows=iter(raw.splitlines(keepends=True))
    for job in (ROOT/'jobs.txt').read_text().splitlines():
        op,*labels=job.split()
        group=[next(rows)]
        h=group[0].decode().split()
        polys=[]
        if op=='flux':
            require(h[:4]==['panel',*labels] and len(h)==6,'panel')
            j,b,n,N,tangent=map(int,h[1:])
            require(80<=N<2400 and tangent==int(b>0 and not(j==0 and n>=41)),'sample metadata')
            for _ in range(1+tangent):
                group.append(next(rows))
                tag,q,count=group[-1].split()
                require(tag==b'poly' and -50<int(q)<=31 and 1<=int(count)<=N,'polynomial')
                poly=[]
                for _ in range(int(count)):
                    group.append(next(rows))
                    require(re.fullmatch(rb'-?\d+ -?\d+\n',group[-1]),'coefficient syntax')
                    poly.append(tuple(map(int,group[-1].split())))
                polys.append((int(q),poly))
            group.append(next(rows))
            require(group[-1].decode().split()[:4]==['integral',*labels],'integral')
        else:
            require(op=='tail' and h[1:3]==labels and h[0] in ('shell','ir'),'tail order')
            N=0
        yield job,b''.join(group),N,polys
    require(next(rows,None) is None,'unconsumed payload')

def records():
    data=list(raw_panels())
    require(len(data)==len(set(t[0] for t in data))==706,'unique jobs')
    require(sum(t[2] for t in data)==93955,'Jost count')
    lines=(ROOT/'modes.txt').read_bytes().splitlines(keepends=True)
    require(len(lines)==75,'mode count')
    reduced=b''.join(b.splitlines(keepends=True)[-1] for _,b,_,_ in data)+b''.join(lines[72:]+lines[:72])
    require(reduced==(ROOT/'enclosures.txt').read_bytes(),'serial input')
    cert=(ROOT/'certificates.txt').read_bytes()
    meta=json.loads((ROOT/'evidence/replay.json').read_text())
    require(meta['workspace']=='jannik-21093' and meta['arch']=='x86_64' and '3.0.1' in meta['version'],'platform')
    require(meta['flags']==['-O2','-O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -ftrapv'],'build flags')
    sources=['kerr_page_r2_cert.cpp','tails_kk.cpp','aggregate.cpp','replay.hpp','grproof/arb_core.hpp']
    require(meta['files']=={n:sha((ROOT/n).read_bytes()) for n in sources},'source snapshot')
    expected=[('kerr_page_r2_cert',j,b) for j,b,_,_ in data]
    expected.extend(('tails_kk',str(i),b) for i,b in enumerate(lines[:72]+[lines[72]+lines[73],lines[74]]))
    expected.append(('aggregate','',cert))
    require(len(meta['rows'])==len(expected)==781,'paired job count')
    for i,(name,job,b) in enumerate(expected):
        worker,exe,arg,size,runs=meta['rows'][str(i)]
        require(worker.startswith('ta-') and (name,job,len(b))==(exe,arg,size),'job metadata')
        require(len(runs)==2 and all(h==sha(b) and t>=0 for h,t in runs),('job digest',i))
    print('PASS paired release and instrumented outputs, 780 jobs + aggregate',meta['app'])
    print('PASS 93955 Jost nodes, serial input',sha(reduced),'certificate',sha(cert))
    return reduced.decode().splitlines(),cert.decode().splitlines()

# Arithmetic below is rational. Keep independent bounds for pi and square roots.
def atan(n):
    s=sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(70))
    return s,s+Q(1,141*n**141)
A,B=atan(5),atan(239)
PI=(16*A[0]-4*B[1],16*A[1]-4*B[0])
def add(xs):
    a,b=zip(*xs)
    return sum(a),sum(b)
def mul(n,x):return tuple(n*t for t in x[::1 if n>=0 else -1])
def sub(x,y):return add([x,mul(-1,y)])
def encl(outer,inner,tag):
    require(outer[0]<=inner[0]<=inner[1]<=outer[1],(tag,outer,inner))
def rpage(f,H):
    R=tuple(H[i]/(8*PI[1-i]*f[1-i]) for i in (0,1))
    P=[]
    scale=10**70
    for i,r in enumerate(reversed(R)):
        b=r/(1+r)
        k=math.isqrt(int(b*scale**2))
        P.append(1-b*Q(k+1-i,scale))
    return R,tuple(P)
def fmt(x,n=24):
    with localcontext() as c:
        c.prec=n+12
        return f'{D(x.numerator)/D(x.denominator):.{n}f}'
def mixture(full,weights):
    return [add(mul(n,full[j][i]) for j,n in zip(SPINS,weights,strict=True)) for i in range(3)]

def calculate(rows,cert):
    totals={j:[] for j in SPINS}
    tails={j:[] for j in SPINS}
    high={m:[] for m in range(1,9)}
    common=[]
    nodes=0
    for s in rows:
        k,*t=s.split()
        if k in ('kk','scalarKerr'):continue
        z=boxes(s)
        require(len(z)==3,'triple')
        if k in ('angular','uv'):
            common.append(z)
            continue
        j,b=map(int,t[:2])
        if k=='integral':
            nodes+=40*int(t[3])
            (high[b//2] if j==0 and int(t[2])>=41 else totals[j]).append(z)
        else:
            require(k in ('ir','shell'),'record')
            tails[j].append(z)
    require(nodes==251240 and sum(map(len,totals.values()))==492 and sum(map(len,high.values()))==89,'quadrature')
    require(len(common)==2 and sum(map(len,tails.values()))==125,'tails')
    print('PASS 492 Schwarzschild and 89 Kerr panels, 251240 quadrature nodes and 125 finite tail records')
    fields={s.split()[0]:boxes(s) for s in cert if s.startswith(('species','photon_graviton','light','balance'))}
    tail={int(s.split()[1]):boxes(s) for s in cert if s.startswith('tail ')}
    full={}
    for j in SPINS:
        full[j]=[]
        for i in range(3):
            piece=add(z[i] for z in totals[j])
            error=add(z[i] for z in tails[j]+common)
            encl(tail[j][i],error,('tail',j,i))
            full[j].append(add([piece,(-error[1] if i==2 else 0,error[1])]))
    pages=[]
    for name,weights in [('photon_graviton',(0,0,1,1)),('light',(0,3,1,1)),('SMG',(4,45,12,1))]+[
        ('species'+str(j),tuple(int(j==k) for k in SPINS)) for j in SPINS]:
        f,H,g=mixture(full,weights)
        R,P=rpage(f,H)
        if name!='SMG':
            for i,z in enumerate([f,H,R,P,g,(g[0]/f[1],g[1]/f[0])]):
                encl(fields[name][i],z,(name,i))
        if not name.startswith('species'):
            pages.append(P)
            print('PASS',name,'P',*(fmt(t) for t in P))
        if name=='light': light=sub(g,mul(2,f))
    for P,v,e in zip(pages,('0.538102453159802903','0.514023904188760223','0.510261893987743576'),
                     ('3.23e-19','2.75e-19','4.48e-19'),strict=True):
        encl((Q(v)-Q(e),Q(v)+Q(e)),P,v)
    minusD= sub(mul(2,full[0][0]),full[0][2])
    require(minusD[0]>0 and light[0]>0,'balance signs')
    threshold=(light[0]/minusD[1],light[1]/minusD[0])
    ds=[sub(light,mul(n,minusD)) for n in (31,32)]
    for i,z in enumerate([threshold,*ds]):encl(fields['balance'][i],z,'balance')
    require(ds[0][0]>0>ds[1][1] and 31<threshold[0]<threshold[1]<32,'integer decision')
    sums=[]
    partial=[boxes(s) for s in cert if s.startswith('partial ')]
    for m in range(1,9):
        sums.append(add(z[0] for z in high[m]))
        encl(partial[m-1][0],sums[-1],'mode')
        encl(partial[m-1][1],add(sums),'partial')
        encl(partial[m-1][2],add(z[2] for i in range(1,m+1) for z in high[i]),'torque')
    excess=100*(partial[-1][1][0]/Q('2.625e-4')-1)
    require(partial[3][1][1]<Q('2.625e-4')<partial[4][1][0] and fmt(excess,2)=='19.76','TCH')
    print('PASS critical count 32, continuous balance',*(fmt(t,13) for t in threshold))
    print('PASS restricted scalar lower',fmt(partial[-1][1][0],22),'excess (%)',fmt(excess,9))
    return full,pages,fields,partial,tail

def main():
    os.chdir(ROOT)
    for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
        os.environ[k]='1'
    require(inventory()==Path('SHA256SUMS').read_text(),'code inventory')
    full,*_=calculate(*records())
    from comparison import compare
    compare(full)
    for name in ['check_bounds.py','maps.py','derive.py']:
        subprocess.run([sys.executable,'-B',name],check=True)
    require(inventory()==Path('SHA256SUMS').read_text(),'inventory changed')
    print('PASS offline verification and complete code inventory',flush=True)
if __name__=='__main__':main()
