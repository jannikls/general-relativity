#!/usr/bin/env python3
"""Check the sealed evidence using the standard library."""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, io, json, os, re, tempfile
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D, getcontext
from pathlib import Path
from functools import lru_cache

ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
import bach, radial_identities
getcontext().prec=100
PI=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068')
R=D('1476.625')/D('1.616255e-35')
CUT=2*PI/(R*R-2*PI)
COUNTS=dict(zip('0.4 0.5 0.7 1.0 1.2 1.4 1.4366 1.6 1.8 2.0 2.2 2.3 2.4'.split(),
                (16,25,37,48,51,52,52,52,48,43,32,24,9)))
FIRST={'1.4':6,'2.3':3,'1.0':6,'1.4366':6,'0.5':3,'2.0':6}
ANCHORS=[l.split() for l in (ROOT/'src/roots.txt').read_text().splitlines()]
FOLDERS=['src','branch','breaker','seed','charged','maxwell','drift','coarse']
def source_id(folder):
    files=sorted(p for p in (ROOT/folder).iterdir() if p.is_file())
    return hashlib.sha256(b''.join(p.name.encode()+b'\0'+p.read_bytes() for p in files)).hexdigest()
previous=json.loads(Path('../versions.json').read_text())['primary']
FILES={}
for k in FOLDERS+['lean']:
    current=source_id(k)
    if current!=previous[k][1]:raise ValueError('source '+k)
    FILES[k]=previous[k][0]
S0=D('0.01951969366738631914475483742')
M0=D('1.03370800916977391019490579')
DEL=D('1e-28')
STEP=D('1e-14')
THEOREMS='center_top ratio decay finite_cut crossing accumulation infinite_roots true_ratio first_order matsubara multiplicity static_jump signed_jump product_sign'.split()

def need(value,label):
    if not value:
        raise ValueError(label)

class Ball:
    def __init__(self,token):
        if token.startswith('['):
            a,b=token[1:-1].split('+/-')
            self.mid,self.rad=D(a.strip() or '0'),D(b)
        else:
            self.mid,self.rad=D(token),D(0)
        need(self.mid.is_finite() and self.rad.is_finite() and self.rad>=0,token)
        self.lo,self.hi=self.mid-self.rad,self.mid+self.rad
        self.norm=abs(self.mid)+self.rad
        self.sign=int(self.lo>0)-int(self.hi<0)
    def has(self,x):
        return self.lo<=D(x)<=self.hi
    def close(self,x,tol):
        return abs(self.mid-D(x))+self.rad<D(tol)
    def within(self,x,tol):
        return abs(self.mid-D(x))+self.rad<=D(tol)
    def overlaps(self,b):
        return self.lo<=b.hi and b.lo<=self.hi

def fields(s):
    return re.findall(r'\[[^\]]+\]|\S+',s)
def balls(t):
    return [Ball(x) for x in t]

def rows(lines,k):
    return [fields(x)[1:] for x in lines if x.startswith(k+' ')]
def one(lines,k):
    data=rows(lines,k)
    need(len(data)==1,k)
    return data[0]

@lru_cache(None)
def law(s,d,t,n):
    return (-(n*PI+d+t)/s).exp()/2

@lru_cache(None)
def atan(x):
    # Half-angle reduction before summing the alternating series.
    u=x/(1+(1+x*x).sqrt())
    return 2*sum((-1)**k*u**(2*k+1)/(2*k+1) for k in range(160))

def check_core(lines,bits):
    need(one(lines,'BITS')[:2]==[str(bits),'FLINT'],'Arb precision')
    s,m,boxes,j=one(lines,'MODEL')
    s,m,j=balls((s,m,j))
    need(s.within('0.7209124871161741611795075899040101030930451390639584436','1.82e-56')
         and m.within('0.901623261338063147716004878','4.95e-28') and int(boxes)==41 and j.lo>1,'separable')
    a,b=balls(one(lines,'MARGINAL'))
    need(a.within('2.54083317596796647098476159856935936','1.98e-36')
         and b.close(a.mid*D(2).sqrt(),'5e-36'),'marginal')
    ph=rows(lines,'PHASE')
    need([r[0] for r in ph]==list(COUNTS),'phase grid')
    data={r[0]:balls(r[1:]) for r in ph}
    def E(mu,n):
        return law(*(x.mid for x in data[mu][:3]),n)
    for mu,(sigma,delta,theta,kappa) in data.items():
        need(max(x.rad for x in (sigma,delta,theta))<D('1e-43') and
             0<sigma.lo<sigma.hi<1 and delta.norm<PI and theta.sign==1 and kappa.hi<0,'phase '+mu)
    need([(r[0],int(r[1])) for r in rows(lines,'COUNT')]==list(COUNTS.items()),'count grid')
    for mu,k,l,h in rows(lines,'COUNT'):
        a,b=balls((l,h))
        need(a.lo>1>b.hi>0 and a.has(E(mu,int(k)-1)/CUT) and b.has(E(mu,int(k))/CUT),'cutoff '+mu)
    pairs=rows(lines,'PAIR')
    need([(r[0],int(r[1])) for r in pairs]==[(u,i) for u in COUNTS for i in range(1,4)],'pair grid')
    for mu,j,r,t in pairs:
        sig=data[mu][0].mid
        ratio=(-sum(atan(2*sig/(2*i+1)) for i in range(int(j)))/sig).exp()
        e=E(mu,1)
        need(Ball(r).has(ratio) and Ball(t).has(ratio*(1+e)/(1+e*ratio)) and Ball(r).hi<Ball(t).lo,'pair '+mu)
    anchors=rows(lines,'ANCHOR')
    need([r[:3] for r in anchors]==ANCHORS and len(anchors)==27,'anchor grid')
    for k,mu,n,l,h,d in anchors:
        need(Ball(l).sign*Ball(h).sign==-1 and Ball(d).norm<D('.0014' if k=='2' else '.00006'),'anchor '+mu)
    grid=[(mu,n) for mu,i in FIRST.items() for n in [i,i+1,*range(10,25 if mu=='2.3' else 21)]]
    roots=rows(lines,'ROOT')
    need([(r[0],int(r[1])) for r in roots]==grid and len(grid)==82,'shooting grid')
    errors={}
    for mu,idx,e,t,a,b,d in roots:
        n=int(idx)
        exp=E(mu,n)
        e,t,a,b,d=balls((e,t,a,b,d))
        # Decimal re-evaluation is a cross-check on printed midpoints.
        need(e.close(exp,exp*D('2e-39')) and t.close(exp/(4*PI*(1+exp)),exp*D('2e-40')),'leading law')
        need(a.sign*b.sign==-1,'lost bracket '+mu+' '+idx)
        if n==10 and mu in ('1.4','1.4366'):
            ref='-7.6062e-30' if mu=='1.4' else '-7.1627e-30'
            need(d.within(ref,'5e-35'),'refutation')
        elif n>=10:
            need(d.norm<D('1e-30'),'relative error')
        if n>=20:
            need(d.norm<=D('1.01e-37'),'deep relative error')
        errors[mu,n]=d
    drift=rows(lines,'DRIFT')
    need([(r[0],int(r[1])) for r in drift]==list(FIRST.items()),'drift grid')
    for mu,idx,a,b in drift:
        a,b=balls((a,b))
        i=int(idx)
        direct=errors[mu,i+1].mid/E(mu,i+1)**2-errors[mu,i].mid/E(mu,i)**2
        need(b.overlaps(data[mu][3]) and a.close(b.mid,b.norm*D('1e-5')) and
             abs(direct-b.mid)<b.norm*D('1e-5'),'log coefficient '+mu)
    for i in range(20,25):
        need(146<-E('2.3',i).ln()<175,'second chart')
    return data

def check_breaker(lines,bits,ph):
    solar=rows(lines,'SOLAR')
    need([(int(r[0]),int(r[1])) for r in solar]==[(bits,j) for j in range(-1,52)],'solar grid')
    prev=D(1)
    for _,j,eps,test in solar:
        j=int(j)
        e=Ball(eps)
        target=D('0.18') if j<0 else D('.8')*law(*(v.mid for v in ph['1.4'][:3]),j)
        need(e.has(target) and prev>e.hi and e.lo>CUT and Ball(test).sign==1-2*(j%2),'solar sign')
        prev=e.lo
    controls=rows(lines,'EXCLUDE')
    need([r[:3] for r in controls]==[[str(bits),m,'64'] for m in ['1.4','1.4366']],'exclusion domains')
    for *_,l,h in controls:
        a,b=balls((l,h))
        need(D('-2e-28')<a.lo<a.hi<b.lo<b.hi<D('-2e-29'),'window')

def check_arc(lines,bits):
    need(one(lines,'GK')==[str(bits),'200','88'],'arc grid')
    join,=balls(one(lines,'JOIN'))
    need(join.has('3.59328073718140293861264755225947238') and join.within('3.593280737181402939','5.27e-19'),'vacuum join')
    arc=rows(lines,'ARC')
    need([int(r[0]) for r in arc]==list(range(-1,88)),'arc sequence')
    for idx,mid,half,f,s,high,worst,defect,norm,res,total in arc:
        i=int(idx)
        mid,half,f,s,high,defect,norm,res,total=balls((mid,half,f,s,high,defect,norm,res,total))
        rad=D('1e-18') if i<0 else D('5e-5')
        need(mid.has(0 if i<0 else -D(2*i+1)/400) and half.has(0 if i<0 else D(1)/400),'arc parameter')
        need(2<f.lo and f.hi<4 and 0<=high.lo<=high.hi<1 and norm.lo>=1 and res.lo>=0
             and 0<=defect.lo<=defect.hi<1 and high.lo<=defect.hi and 0<=total.lo<=total.hi<D('.86') and defect.hi+norm.hi*(res.hi/rad+40*rad)<1,'arc contraction')
    ends=rows(lines,'END')
    need([int(r[0]) for r in ends]==list(range(88)),'endpoints')
    prev=join.lo
    for i,fr,sg,h in ends:
        f,s,h=balls((fr,sg,h))
        need(f.hi<prev and h.hi<0 and s.sign==(1 if int(i)<=81 else -1),'discriminant switch')
        expected=48-64*D(int(i)+1)/200-3*f.mid**2
        need(abs(s.mid-expected)<=s.rad+3*f.rad*(2*f.norm+f.rad),'constraint coordinate')
        prev=f.lo

def check_coarse(lines,bits):
    spec=one(lines,'CHARGED')
    need(spec[:4]==[str(bits),'30','18','42'] and Ball(spec[-1]).has('.5'),'coarse grid')
    need(one(lines,'SAME_SIGN')==[str(bits)],'coarse control')
    probe=rows(lines,'SAMPLE')
    need(len(probe)==2,'coarse samples')
    for line,shift in zip(probe,(-DEL,DEL)):
        s,m,g,a,b,q=balls(line)
        rad=D('1e-62' if bits==256 else '1e-108')
        need(s.has(S0+shift) and m.has(M0) and g.has('.5') and a.hi+b.hi/rad<1
             and q.hi<D('-1e-17') and q.lo>D('-1.1e-17'),'coarse sign')

def check_charged(lines,bits,fine):
    spec=one(lines,'CHARGED')
    gauge=D('.8' if fine else '.5')
    need(spec[:4]==[str(bits)]+('50 34 74' if fine else '42 27 60').split() and Ball(spec[-1]).has(gauge),'basis')
    samples=rows(lines,'SAMPLE')
    need(len(samples)==5,'charged probes')
    values=[]
    for i,line in enumerate(samples):
        s,m,g,a,b,q=balls(line)
        rad=D('1e-24' if i==2 else '1e-62' if bits==256 else '1e-108')
        need(a.lo>=0 and b.lo>=0 and a.hi+b.hi/rad<1,'background contraction')
        need(s.has(S0+[-DEL,DEL,0,0,0][i]) and m.has(M0+[0,0,0,-STEP,STEP][i]) and g.has(gauge),'probe')
        if i==2:
            need(s.has(S0-DEL) and s.has(S0+DEL) and q.has(0) and q.norm<D('1e-5'),'spin box')
        else:
            need(s.rad<D('1e-39') and m.rad<D('1e-38') and q.rad<D('1e-43'),'small box')
        values.append(q)
    a,b,_,c,d=values
    need([v.sign for v in (a,b,c,d)]==[1,-1,1,1],'spin sign')
    spin,mass,g2,gs=balls(one(lines,'PARABOLA'))
    need(spin.close(S0,DEL) and mass.close(M0,'2e-27') and g2.close('1.022427909','1e-8')
         and gs.close('-.629014985','1e-8'),'estimator')
    need(spin.close(S0-DEL*(a.mid+b.mid)/(b.mid-a.mid),'1e-38')
         and mass.close(M0-STEP*(d.mid-c.mid)/(2*(c.mid+d.mid-a.mid-b.mid)),'5e-30'),'interpolant')

def exact_drift():
    from fractions import Fraction as Q
    for p in map(Q,range(3,15)):
        d=-p*p-5*p-6
        for u in (-1,0,1):
            def U(q):return 2*u*(q+2)
            def V(q):return u*(q+4)
            def P(q):return q*(q-p)*(q+5+p)
            def T(q):return q*(q-1)*(q-2)
            c1=U(p+1)/P(p+1)
            c2=(U(p+2)*c1+V(p+2))/P(p+2)
            b2=T(p)/P(p-2)
            b1=(T(p+1)*c1+U(p-1)*b2)/P(p-1)
            val=(T(p+2)*c2+U(p)*b1+V(p)*b2)/p
            need(val*(4*d+3)==u*(2*d-11+2*u),'drift rational identity')
    print('Exact logarithmic coefficient identity passed')

def check_band(lines,bits):
    need(one(lines,'DRIFT_BAND')==[str(bits),'340','2416','1000'],'drift band')
    idx,worst=one(lines,'DRIFT_MIN')
    need(idx=='340' and Ball(worst).close('.088137979465937500919','1e-18'),'band minimum')
    cells=rows(lines,'CELL')
    need([int(t[0]) for t in cells]==[340,*range(400,2401,100),2415],'drift samples')
    for idx,nu,slope,lower in cells:
        v,d,b=balls((nu,slope,lower))
        c=D(idx)/1000
        need(d.lo>0 and b.lo>D('.02') and v.lo>0,'band signs')
        # A check at the printed precision, with the negative term evaluated at the correct end.
        t=2*v.mid-11
        nominal=(4*(v.mid-(c+D('.001'))**2)+3)*c*d.mid/2+t*(c+(D('.001') if t<0 else 0))**2
        need(abs(b.mid-nominal)<D('.0002'),'cell derivative bound')

def check_maxwell(lines,bits):
    b,n,a,z=one(lines,'MAXWELL')
    a0=D('0.492594702921487117533264442325377975164330156')
    z0=D('0.161205287117379896055260720166605950764681375')
    need((int(b),int(n))==(bits,160) and Ball(a).has(a0) and Ball(z).has(z0),'charged path')
    arc,force=rows(lines,'ARC'),rows(lines,'FORCE')
    grid=[*range(160),-1]
    need([int(r[0]) for r in arc]==[int(r[0]) for r in force]==grid,'Maxwell grid')
    for (_,val,f,uv),(i,mid,half,o,h,high,_,defect,norm,res,total) in zip(force,arc):
        val,f,uv=balls((val,f,uv))
        need(val.lo>0 and f.hi<3 and uv.hi<500,'Maxwell source')
        mid,half,o,h,high,defect,norm,res,total=balls((mid,half,o,h,high,defect,norm,res,total))
        i=int(i)
        rad=D('1e-32' if i<0 else '3e-4')
        need(mid.has(a0 if i<0 else a0*(2*i+1)/320) and half.has(0 if i<0 else a0/320),'charged parameter')
        need(o.has(z0.sqrt()) and h.lo>0 and 0<=high.lo<=high.hi<1 and norm.lo>=1 and res.lo>=0
             and 0<=defect.lo<=defect.hi<1 and high.lo<=defect.hi and 0<=total.lo<=total.hi<D('.53') and defect.hi+norm.hi*(res.hi/rad+3*rad)<1,'charged contraction')
    r,k,e2,q,j=balls(one(lines,'AXIS'))
    s,mu=balls(one(lines,'LABELS'))
    need(r.close('.867244458444175046557778112742','2e-30') and k.close('1.00227785500052861985205964413','2e-29')
         and e2.close('2.204580193818985278768964826438','2e-30'),'Maxwell axis')
    need(q.close('1.46160535720839043255572605708','2e-29')
         and j.close('.041715625105770522771425135','8e-28'),'Maxwell charges')
    m2=(q.mid**2+(q.mid**4+4*j.mid**2).sqrt())/2
    need(s.within('0.019519693667386319144754837','5.72e-28') and s.close(j.mid/m2,'2e-27') and mu.within(M0,'4.02e-30')
         and mu.close((m2/2).sqrt(),'5e-29'),'Maxwell labels')


def check_lean(log):
    code=(ROOT/'lean/Tower.lean').read_text()
    need(not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|sorryAx)\b',code),'Lean shortcut')
    need(re.findall(r'^theorem (\w+)',code,re.M)==THEOREMS,'theorem set')
    need(log.startswith('HOST hetzner INPUT '+FILES['lean']+'\nprivate build')
         and 'Lean (version 4.37.1,' in log,'Lean source and version')
    axioms=re.findall(r"^'Tower\.(\w+)' depends on axioms: \[([^\]]*)\]$",log,re.M)
    need([r[0] for r in axioms]==THEOREMS and all(set(a.split(', '))<={'propext','Quot.sound','Classical.choice'} for _,a in axioms),'axioms')
    need('\nBASELINES 14\n' in log and log.endswith('REJECTED 14/14\n') and
         re.findall(r'^REJECT (\w+) .* Bad\.lean:\d+:\d+: error:',log,re.M)==THEOREMS,'Lean controls')

def blocks(text,folder,host):
    lines=text.splitlines()
    # SSH can deliver the final stderr timing line after stdout's cleanup marker.
    if folder in ('charged','coarse'):
        lines=[l for l in lines if not re.fullmatch(r'time [0-9.]+',l)]
    need(lines[0]=='HOST '+host+' INPUT '+FILES[folder],'source digest')
    need(lines[-1]=='CLEAN' and text.count('\nCLEAN\n')==1,'cleanup')
    need(not re.search('ERROR|AddressSanitizer|UndefinedBehaviorSanitizer|runtime error|FAIL|\\bnan\\b|\\binf\\b',text,re.I),'run failure')
    starts=[i for i,t in enumerate(lines) if t.startswith('BUILD ')]
    need([lines[i] for i in starts]==['BUILD release -O3 -ftrapv',
        'BUILD checked -O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -ftrapv'],'build modes')
    for beg,end in zip(starts,[starts[1],len(lines)-1]):
        group=lines[beg+1:end]
        if folder=='seed':
            need(len(group)==47 and group[0].startswith('PATH 0.01950'),'seed shape')
            ref=(ROOT/'charged/guess.txt').read_text().split()
            need(len(ref)==46 and all(abs(D(x)-D(y))<D('1e-8') for x,y in zip(group[1:],ref)),'guess')
            continue
        chunks=[]
        current=[]
        for line in group:
            if folder in ('charged','coarse') and line.startswith(('newton ','time ','test ')):
                continue
            if line=='DONE':
                chunks.append(current)
                current=[]
            else:
                current.append(line)
        need(not current and len(chunks)==(4 if folder=='charged' else 2),'completed sections')
        for i,chunk in enumerate(chunks):
            yield (256 if i<len(chunks)//2 else 512),chunk

def tables(core,breaks,arc):
    specs=[
        ('phases','PHASE','mu sigma delta_far theta_0 kappa_pi_over_sigma_squared',core),
        ('counts','COUNT','mu count last_over_cutoff next_over_cutoff',core),
        ('pairs','PAIR','mu k epsilon_ratio T_ratio_at_n1',core),
        ('anchors','ANCHOR','minus_log10_epsilon mu_center n sign_left sign_right E_over_epsilon_minus_one',core),
        ('roots','ROOT','mu n E MT_leading sign_left sign_right root_over_E_minus_one',core),
        ('drift','DRIFT','mu first_n measured_difference theory',core),
        ('solar','SOLAR','bits j epsilon residual',breaks),
        ('exclusions','EXCLUDE','bits mu subdivisions lower upper',breaks),
        ('vacuum','END','segment f0 S h2',arc)]
    for name,key,header,src in specs:
        buf=io.StringIO()
        out=csv.writer(buf,delimiter='\t',lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows(src,key))
        yield ROOT/'results'/(Path(name+'.tsv')),buf.getvalue()

def audit(path,archived=True):
    leantxt=(path/'lean.log').read_text()
    check_lean(leantxt)
    samples={}
    overlap={}
    def compare(key,x):
        if key in overlap:
            l,r=overlap[key]
            need(l<=x.hi and x.lo<=r,'cross-run mismatch '+str(key))
            overlap[key]=max(x.lo,l),min(x.hi,r)
        else:
            overlap[key]=x.lo,x.hi
    for host in ('studio','hetzner2','hetzner3'):
        for folder in FOLDERS:
            fname=('' if folder=='src' else folder+'-')+host+'.log'
            log=(path/fname).read_text()
            for i,(bits,ls) in enumerate(blocks(log,folder,host)):
                if folder=='src':
                    ph=check_core(ls,bits)
                    for tag,start in [('PHASE',1),('ROOT',2),('ANCHOR',3),('DRIFT',2),('PAIR',2),('COUNT',2),('MODEL',0),('MARGINAL',0)]:
                        for n,row in enumerate(rows(ls,tag)):
                            data=balls(row[start:])
                            if tag=='ROOT': data=data[:2]+data[-1:]
                            for j,x in enumerate(data):
                                compare((tag,n,j),x)
                if folder=='branch':
                    check_arc(ls,bits)
                    for k,row in enumerate(rows(ls,'END')):
                        for j,x in enumerate(balls(row[1:])):
                            compare(('END',k,j),x)
                if folder=='breaker':
                    check_breaker(ls,bits,ph)
                if folder=='charged':
                    check_charged(ls,bits,i%2)
                    for j,x in enumerate(balls(one(ls,'PARABOLA'))):
                        compare(('PARABOLA',i%2,j),x)
                if folder=='coarse':
                    check_coarse(ls,bits)
                if folder=='drift':
                    check_band(ls,bits)
                    compare(('band',0),Ball(one(ls,'DRIFT_MIN')[1]))
                if folder=='maxwell':
                    check_maxwell(ls,bits)
                    for tag in ('AXIS','LABELS'):
                        for j,x in enumerate(balls(one(ls,tag))):
                            compare((tag,j),x)
                if host=='studio' and i==0: samples[folder]=ls
            if host=='studio': samples[folder+'-log']=log
        print(host,'passed release and checked, Arb 256 and 512, seed and cleanup')
    if archived:
        for f,expected in tables(samples['src'],samples['breaker'],samples['branch']):
            need(f.read_text()==expected,'table '+str(f))
        meta=json.loads((ROOT/'results/search.json').read_text())
        need(all(isinstance(v,list) and v for v in meta.values()),'priority query error')
        for ref,record in [('2608.09847','3189308'),('2610.40780','3220990'),('2207.04373','2109061')]:
            need(meta['arxiv:'+ref][1][0][:2]==[record,ref],'INSPIRE record')
        mutations(samples,leantxt)
    print('Lean 4.37.1 passed, 14/14 live rejections logged,',len(overlap),'cross-run intersections')

def mutations(s,lean):
    # Each control goes directly to its semantic validator without SHA256SUMS.
    jobs=[]
    def corrupt(folder,key,k,j,value,test):
        lines=s[folder][:]
        i=[n for n,l in enumerate(lines) if l.startswith(key+' ')][k]
        tokens=fields(lines[i])
        need(tokens[j]!=value,'unchanged mutation')
        tokens[j]=value
        lines[i]=' '.join(tokens)
        jobs.append((key,lambda:test(lines)))
    ph=check_core(s['src'],256)
    for k,j,val in [('PHASE',3,'0'),('MODEL',1,'0.72'),('ROOT',-1,'1e-4'),('COUNT',2,'15'),('ANCHOR',4,'0'),('PAIR',3,'1'),('DRIFT',3,'1')]:
        corrupt('src',k,0,j,val,lambda x:check_core(x,256))
    for k,i,j,val in [('SOLAR',21,-1,'0'),('EXCLUDE',0,-1,'1')]:
        corrupt('breaker',k,i,j,val,lambda x:check_breaker(x,256,ph))
    for k,i,j,val in [('ARC',40,-1,'2'),('END',82,3,'1')]:
        corrupt('branch',k,i,j,val,lambda x:check_arc(x,256))
    for i,j,val in [(1,-1,'1'),(2,4,'1')]:
        corrupt('charged','SAMPLE',i,j,val,lambda x:check_charged(x,256,False))
    corrupt('maxwell','FORCE',94,2,'-1',lambda x:check_maxwell(x,256))
    corrupt('maxwell','LABELS',0,1,'0.01952',lambda x:check_maxwell(x,256))
    corrupt('drift','DRIFT_MIN',0,2,'-0.01',lambda x:check_band(x,256))
    corrupt('coarse','SAMPLE',0,-1,'1e-17',lambda x:check_coarse(x,256))
    for key,idx,col,value in [
        ('ROOT',next(i for i,r in enumerate(rows(s['src'],'ROOT')) if r[:2]==['1.4','20']),-1,'[+/- 1.05e-37]'),
        ('ROOT',next(i for i,r in enumerate(rows(s['src'],'ROOT')) if r[:2]==['1.4','10']),-1,'-7.1e-30'),
        ('MODEL',0,1,'[0.7209124871161741611795075899040101030930451390639584436 +/- 1.9e-56]')]:
        corrupt('src',key,idx,col,value,lambda x:check_core(x,256))
    corrupt('branch','JOIN',0,1,'[3.593280737181402939 +/- 5.6e-19]',lambda x:check_arc(x,256))
    corrupt('branch','ARC',0,-6,'-1',lambda x:check_arc(x,256))
    corrupt('maxwell','LABELS',0,1,'[0.019519693667386319144754837 +/- 6.1e-28]',lambda x:check_maxwell(x,256))
    corrupt('maxwell','LABELS',0,2,'[1.03370800916977391019490579 +/- 4.5e-30]',lambda x:check_maxwell(x,256))
    corrupt('maxwell','ARC',0,-1,'0.96',lambda x:check_maxwell(x,256))
    jobs.append(('axioms',lambda:check_lean(lean.replace('propext','extraneous',1))))
    jobs.append(('reject',lambda:check_lean(lean.replace('REJECT ratio','ACCEPT ratio',1))))
    jobs.append(('sanitizers',lambda:list(blocks(s['src-log'].replace('-fsanitize=address,undefined',''), 'src','studio'))))
    for key,test in jobs:
        try: test()
        except ValueError: continue
        raise ValueError('surviving mutation '+key)
    print(len(jobs),'of',len(jobs),'independent evidence corruptions rejected')

if __name__=='__main__':
    bach.check()
    radial_identities.check()
    exact_drift()
    audit(ROOT/'evidence')
    print('PASS')
