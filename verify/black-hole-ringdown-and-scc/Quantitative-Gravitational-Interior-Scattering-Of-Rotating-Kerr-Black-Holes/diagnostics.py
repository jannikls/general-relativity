"""Portable offline checks on the two remote calculations and summary tables."""
if not __debug__: raise SystemExit("Unoptimized Python required")
import csv,math,io,re
from decimal import Decimal as D, localcontext
from pathlib import Path
from personal import jobs,digest,SPINS,MODES
from coefficient_check import check

def need(ok,error):
    if not ok: raise ValueError(error)

def provenance(task):
    src,args,path=jobs(task)
    blob=Path(path).read_bytes()
    lines=blob.splitlines(keepends=True)
    sizes=([4]*41+[2]*18+[4]*32+[1]*5) if task=="scatter" else [22]*len(args)
    need(sum(sizes)==len(lines) and len(args)==len(sizes),task)
    chunks=[]
    for s,arg in zip(sizes,args):
        block=lines[:s]; del lines[:s]
        chunks.append(b''.join(block))
        if task!="scatter":
            prefix=arg.split()[:3]
            need(all(z.decode().split(',')[1:4]==prefix for z in block),arg)
        else:
            tags=block[0].decode().split()
            if arg=="static":need(tags[0]=="STATIC",arg)
            elif arg.startswith("axis"):need(tags[:3]==["AXIS",*arg.split()[1:]],arg)
            elif arg.startswith("panel"):need(tags[:2]==["TAIL",arg.split()[1]],arg)
            elif arg.startswith("limit"):need(tags[:3]==["LIMIT",*arg.split()[1:]],arg)
            else:need(tags[:4]==["MODE",*arg.split()],arg)
    return chunks

def interval(t):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(45|60)',t)
    need(m,t)
    a,b,p=map(int,m.groups())
    need(0<=b-a<=2,t)
    return D(a).scaleb(-p),D(b).scaleb(-p)

def mid(t):
    a,b=interval(t)
    return (a+b)/2

def encl(t,w):
    a,b=interval(t)
    need(a<=w<=b,(t,w))

def scattering():
    with localcontext() as ctx:
        ctx.prec=95
        modes={}; cells={}; edge={}; stat={}; axis={}; tail={}; limits=set()
        for line in Path('scattering.txt').read_text().splitlines():
            t=line.split()
            if t[0]=='MODE':
                a,l,m,s,N=map(int,t[1:6])
                need(len(t)==14 and N>=840,line)
                L,x,y,u,v,r,z,b=map(mid,t[6:])
                need(b>0 and abs((x*x+y*y).sqrt()-b)<D('2e-45'),line)
                modes[a,l,m,s]=(L,x,y,u,v,r,z,b)
            elif t[0]=='LIMIT':
                import mpmath as mp
                l,m=map(int,t[1:3])
                with mp.workdps(85):
                    L,x,y,u,v,r,z=[mp.mpf(str(mid(b))) for b in t[3:]]
                    disc=mp.sqrt(9+4*L-4*m*m)
                    c=3-2j*m
                    T=mp.gamma(c)/(mp.gamma((5-2j*m-disc)/2)*mp.gamma((5-2j*m+disc)/2))
                    U=(L+2+1j*m)*(L+3j*m)*T/mp.fprod(j-2j*m for j in (2,1,0,-1))
                    need(abs(T-x-1j*y)+abs(U-u-1j*v)+abs(abs(T)-r)+abs(abs(U)-z)<mp.mpf('1e-42')
                         and min(r,z)>.03,'gamma limit')
                limits.add((l,m))
            elif t[0]=='STATIC':
                l,s=map(int,t[1:3])
                stat[l,s]=tuple([int(t[3]),mid(t[4]),int(t[5]),int(t[6]),mid(t[7])])
            elif t[0]=='AXIS':
                a,l,s=map(int,t[1:4])
                b=D(a)/1000;e=(-1)**l;u=(1-b*b).sqrt()
                exact=D(e)/(1-u) if s==-2 else -D(e)/(1+u)
                refl=-D(e)/(6 if l==2 else 30) if s==-2 else -D(e)*(6 if l==2 else 30)*u*u/(b*b)
                encl(t[4],exact)
                need(abs(mid(t[5])-exact)+abs(mid(t[6]))<D('1e-40') and
                     abs(mid(t[7])-refl)+abs(mid(t[8]))<D('1e-40') and
                     0<=interval(t[9])[0]<=interval(t[9])[1]<D('1e-40'),line)
                axis[a,l,s]=exact
            else:
                need(all(re.fullmatch(r'[1-9]\d{39}e-\d+',v) for v in t[-2:]),line)
                vals=tuple(map(D,t[-2:]))
                need(min(vals)>0,line)
                i=int(t[1])
                if t[0]=='CELL':cells[i,int(t[2])]=vals
                elif t[0]=='EDGE':
                    edge[i]=vals
                    E=D('1e30')*32*D(1024)**260;Z=D('1e32');n=2*i
                    y=D(n*(4+n*n)*(1+n*n))/(18*(2*E*Z+Z*Z))
                    for bound,target in zip(vals,(y,y/(D(20).sqrt()*17))):
                        need(D('0.99999999999999999999999999999999999999')<bound/target<1,line)
                elif t[0]=='TAIL':
                    tail[i]=vals
                    for bound,target in zip(vals,(1/(1+(D(i+1)/32)**2),(1+(D(i)/32)**2)/2)):
                        need(0<target-bound<D('4e-40'),line)
                else:raise ValueError(line)
        signs=(-2,2)
        need(limits==set(MODES),'scaled extremal limits')
        need(set(modes)=={(a,l,k*m,s) for a in SPINS for l,m in MODES for k in (-1,1) for s in signs},'grid')
        need(set(axis)=={(a,l,s) for a in (1,*SPINS) for l in (2,3) for s in signs},'axis')
        need(set(cells)=={(i,m) for i in range(1,32) for m in (1,2,3)} and
             set(edge)=={1,2,3} and set(tail)==set(range(32)),'coverage')
        need(tuple(min(v[i] for v in cells.values()) for i in (0,1))==(
            D('7884815006481973840143385828485097787316e-429'),
            D('1670874145533998279077689454214411804460e-435')),'bounds')
        for (a,l,m,s),v in modes.items():
            w=modes[a,l,-m,s]
            need(all(v[i]==(-1 if i in (2,4,6) else 1)*w[i] for i in range(8)),'conjugation')
            b=D(a)/1000;t=b/(1+(1-b*b).sqrt());j=int(t*32);k=int(s==2)
            limit=cells[j,abs(m)][k] if j else edge[abs(m)][k]/(1+abs(m)/(2*t))**(150+3*k)
            need(v[-1]>limit,'cell vs point')
        for (l,s),b in {(2,-2):36,(2,2):14,(3,-2):-260,(3,2):-214}.items():
            e=(-1)**l
            need(stat[l,s]==(-e,b,0,e,-12 if l==2 else -60),'static')
        need(check()==80,'TS checks')
        return modes,cells

def evolution():
    runs={};cuts={}
    for task in ('evolve','tidal'):
        _,args,path=jobs(task)
        with open(path,newline='') as f:
            data=list(csv.reader(f))
        need(len(data)==len(args)*22,path)
        for arg in args:
            a,A,n=map(int,arg.split()[:3])
            key=task,a,A,n
            section=data[:22];del data[:22]
            expected=[(p,q) for p in (2,4,7) for q in range(1,8)]
            for row,(p,q) in zip(section,expected):
                need(len(row)==18 and row[:6]==['CUT',*map(str,(a,A,n,p,q))],key)
                vals=tuple(map(float,row[6:]))
                need(all(map(math.isfinite,vals)) and min(vals[::2])>0,key)
                cuts[key,p,q]=vals
            err=section[21]
            need(len(err)==18 and err[:4]==['ERR',*map(str,(a,A,n))],key)
            E=tuple(map(float,err[4:]))
            need(all(map(math.isfinite,E)) and min(E[:12])>0 and all(E[k]<=E[k+5] for k in range(5)),key)
            if n==64:
                need(E[10]>1 and E[11]>.9 and E[4]<.02,key)
                if A==0:need(0<E[12]<.008 and abs(E[13])<.002,key)
                else:need(E[12]==0 and abs(E[13])>.7,key)
            runs[key]=E
    return runs,cuts

def convergence(runs,cuts):
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(['family','spin_milli','amplitude_milli','quantity','N16','N32','N64','order16_32','order32_64'])
    for family,a,A,n in runs:
        if n!=64:continue
        keys=[(family,a,A,k) for k in (16,32,64)]
        for col,name in enumerate(('Hamiltonian','momentum_norm','Raychaudhuri_v','Raychaudhuri_u','Ricci_norm',
                                  'peak_H','peak_M','peak_v','peak_u','peak_Ricci','min_local_R','min_F',
                                  'Kerr_K_error','symmetry_J','R','Hawking','K_pole','K_equator')):
            y=[runs[k][col] if col<14 else cuts[k,7,7][(0,1,3,11)[col-14]] for k in keys]
            orders=['','']
            if col<5 or (col==12 and not A):
                need(y[0]>y[1]>y[2]>0,(family,a,A,name,y))
                orders=[f'{math.log2(x/z):.5f}' for x,z in zip(y,y[1:])]
            w.writerow([family,a,A,name,*(f'{x:.12e}' for x in y),*orders])
    return buf.getvalue()

