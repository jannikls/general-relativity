"""Offline reduction of interval endpoints and formal receipts. Python 3.10+."""
from pathlib import Path
from decimal import Decimal as D, localcontext, getcontext
from fractions import Fraction as Q
import hashlib, re, os, sys, tempfile, subprocess, shlex, csv
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
getcontext().prec=210

def check(ok, msg):
    if not ok: raise ValueError(msg)
require=check
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def inventory():
    expected={}
    for line in Path('SHA256SUMS').read_text().splitlines():
        h,k=line.split('  ',1)
        check(k not in expected,k)
        expected[k]=h
    got={p.as_posix():sha(p) for p in Path('.').rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts}
    check(expected==got,'companion checksums')
    print('PASS',len(got),'companion hashes')

def ref():
    # Independent summation. The entire improved block from j=16 telescopes.
    def atan(n):
        return sum((-1)**j/(D(n)**(2*j+1)*(2*j+1)) for j in range(160))
    pi=16*atan(5)-4*atan(239)
    factor=1/(12800*pi*pi)
    result={}
    for b in [4,8]:
        h=D('2.36' if b==4 else '1.29')
        m,s=D(17)/8,D(15)/8
        k=D(27)/(32*(32+b))
        c=D(-3)/(8+b)
        boost=4/c**2
        w=D(1)/16384
        t=D(128).ln()
        T=(9/(w*512*508)).exp()/64/(1-4*w*(536*t-508+12*t*t))
        gap=(1-T*T).sqrt()-(2*pi*w/k).exp()*s/m
        low=3*w*w*gap*gap/((4*pi*w/k).exp()-1)/(16*pi*pi)
        sband=D('1e-6')*D('.323' if b==4 else '.2257')**2/(4*pi*pi)
        pband=D('3e-17')*D('2.46e-6' if b==4 else '7.16e-7')**2/(4*pi*pi)
        cap=D('.00159' if b==4 else '.00115')
        U=(m*(k*k/24).sqrt()+(s*s*k*k/24+s*cap).sqrt())**2/(8*pi*pi)
        coeff=factor*(D('.47')**2/2+h**2/4)
        origCoeff=factor*(D('.5')+D('2.2' if b==4 else '1.1')**2)
        r={'s.floor':sband,'p.floor':pband,'oldLower0':low,'lower':boost*(low+sband+pband),
           'monoUpper':U,'oldTail':boost*3*origCoeff/(2*2304**2),'tail':boost*origCoeff/2305**2,
           'smallTail':boost*coeff/2305**2}
        total=U+coeff/256
        for j in range(1,16):
            n=D(j*j+j).sqrt()
            m=max(n,D(3))
            cost=D('.25' if j<4 else '.027' if j<8 else '.012')/n
            start=D('1.25')/n.sqrt()
            atten=(-D('1.82')*n).exp()
            a=(D('1.05')+start*(1+atten))/(2-cost-D('1.05')/n)
            ex=(D('.48')/n).exp()
            L=(start*atten+cost*a)*ex+D('.525')*(ex-1/ex)
            val=(2*j+1)*factor*((n*L)**2/2+D('.3025')*(m/n).ln()+h*h/(4*m**4))
            total+=val
            if j<3:r['better'+str(j)]=val
        for j in [16,2304]:
            r['better'+str(j)]=coeff*(1/D(j)**2-1/D(j+1)**2)
        r['upper']=total*boost
        result.update({'IE'+str(b)+'.'+n:Q(x) for n,x in r.items()})
    return result

def spherical(log):
    require(log.count('BITS ')==2 and log.count('PASS ')==2,'precisions')
    for bits in (256,512):
        section=log.split('BITS '+str(bits)+'\n')[1].split('PASS '+str(bits)+'\n')[0]
        row={}
        for line in section.splitlines():
            key,a,b,e=line.split()
            a,b,e=int(a),int(b),int(e)
            require(0<a<=b and abs(e)<5000 and key not in row,key)
            row[key]=a*Q(2)**e,b*Q(2)**e
        require(len(row)==102,('count',len(row)))
        for b in (4,8):
            def value(k):return row['IE'+str(b)+'.'+k]
            caps={'arc1':'1.05','arc3':'76','arcM':'1.5','arcD':'20','weight0':'.25','weight1':'.027',
                  'weight2':'.012','weight3':'.0059','low1':'.96','low3':'.84','lowM':'.12',
                  'high1':'.94','high3':'4.4' if b==4 else '2.3','highM':'.24','start':'1.25',
                  'K2':'.00159' if b==4 else '.00115','s.err':'.033','p.err':'1.2e-9',
                  'oldTotal':'.07829' if b==4 else '.13838','oldTail':'7.645e-10' if b==4 else '4.352e-10',
                  'upper':'.024056' if b==4 else '.040964','smallTail':'1.434e-10' if b==4 else '8.925e-11'}
            floors={'depth':'1.82','length':'30','s.gap':'.323' if b==4 else '.2257',
                    'p.gap':'2.46e-6' if b==4 else '7.16e-7','lower':'1.7051e-7' if b==4 else '1.4895e-7'}
            for k,v in caps.items():require(value(k)[1]<Q(v),k)
            for k,v in floors.items():require(value(k)[0]>Q(v),k)
            for j in (1,2,16,2304):
                require(value('better'+str(j))[1]<value('U'+str(j))[0],'upper')
            for key,steps in [('s.steps',106),('p.steps',297 if b==4 else 308)]:
                require(value(key)==(steps,steps),key)
        yield row

def sphere(log):
    rows=list(spherical(log))
    refs=ref()
    for k in rows[0]:
        require(all(set(r)==set(rows[0]) for r in rows),'keys')
        # Directed mesh estimates depend on library and precision. Compare
        # only expressions of common constants as balls of the same number.
        if k not in refs and not re.search(r'\.(U\d+|oldTotal|[sp]\.steps)$',k):continue
        lo=max(r[k][0] for r in rows)
        hi=min(r[k][1] for r in rows)
        require(lo<=hi and hi-lo<lo*Q(1,10**130),'agreement '+k)
        if k in refs:
            err=lo*Q(1,10**185)
            require(lo-err<=refs[k]<=hi+err,'reduction '+k)
    require(set(refs)<=set(rows[0]),'missing reference')

    return rows

def readballs(s):
    check(re.fullmatch(r'FLINT 3\.[^\n]+\nBITS 256\n.*?PASS 256\nBITS 512\n.*?PASS 512\n',s,re.S),'format')
    out=[]
    for bits in (256,512):
        d={}
        for ln in s.split(f'BITS {bits}\n')[1].split(f'PASS {bits}\n')[0].splitlines():
            key,a,b,exp=ln.split()
            a,b,exp=map(int,(a,b,exp))
            check(abs(exp)<5000 and a<=b and key not in d,key)
            d[key]=(a*Q(2)**exp,b*Q(2)**exp)
        out.append(d)
    return out

def tight_values():
    # Decimal is a redundant endpoint check. Only the Arb bounds are directed.
    with localcontext() as ctx:
        ctx.prec=185
        def atan(q):return sum(D(-1)**i/(D(q)**(2*i+1)*(2*i+1)) for i in range(150))
        pi=16*atan(5)-4*atan(239)
        ans={}
        def add(tag,**items):ans.update({f'new.{tag}.{k}':Q(v) for k,v in items.items()})
        for i in (25,50,70,90,-4,-8):
            a=D(max(0,i))/25
            b=(16-a*a).sqrt()+4 if a else D(4)
            k=(b-4)/(8*b) if a else D(27)/(32*(32-i))
            Ap=b*b+a*a
            Am=1+a*a
            tag=f'a{i}' if a else f'flatIE{-i}'
            w=D(2)**(-17)
            R=D(1800)
            Z=(R/b).ln()
            L=R*Z-R+b+24*(Z+Z*Z/2)
            v=2*w*a*a/b
            err=D(2).sqrt()*(4*w*L+v*v.exp())
            j=(8/R**2 if a else 24/(R*(R-8)))+a*a/(3*R**3)+(2*a*w)**2/R
            trans=2*Ap.sqrt()*(j/w).exp()/(R*(1-err))
            eta=(Ap/Am).ln()/2+w*a*a
            gap=(1-trans**2).sqrt()-(2*pi*w/k).exp()*((2*eta).exp()-1)/((2*eta).exp()+1)
            mono=3*(w*gap*(1-8*(a*w)**2))**2/(16*pi*pi*Am*((4*pi*w/k).exp()-1))
            add(tag,error=err,trans=trans,gap=gap,C0=mono)
            if not a:continue
            O=a/Ap
            low=9*O/20
            high=11*O/20
            f=(2*b-b)*(2*b-8+b)/(4*b*b+a*a)
            J=2*b*b*high*O/(b-4)+high*a/(b*f)+(2+(a*high)**2)/b+b/Ap+a*a/(3*b**3)
            tau=low/high*(-J/low).exp()
            dip=3*(1-2*(a*high)**2)**2*(a/Am-high)*(high-low)*tau/(16*pi*pi*Am)
            add(tag,J=J,amplification=tau,C1=dip)
            for beta in (4,8):
                fac=(D(2)*(8+beta)/3)**2
                add(tag+f'.IE{beta}',B=fac*mono,U=fac*dip)
        X=D(1)/32
        ans['cross.ratio']=Q((1+3*X)/3+(2*X.sqrt()).sqrt()*D(3).sqrt()/2)
        for h,gamma in [(1,D(6)),(2,D(2)),(4,3*pi.sqrt()/4)]:
            k=D(h)/2
            shape=2+1/k
            term=D(1)
            lower=D(0)
            for i in range(150):
                lower+=term/(shape+i)
                term/=(-2*(i+1))
            ans['weight.'+str(h)]=Q((gamma*D(2)**shape-lower)/k)
        return ans

floors={25:('8.3382e-11','1.2604e-27','1.4823e-10','2.2407e-27'),
        50:('2.0201e-10','1.2898e-16','3.5913e-10','2.2929e-16'),
        70:('3.3269e-10','5.9678e-14','5.9145e-10','1.0609e-13'),
        90:('4.3359e-10','2.4626e-13','7.7083e-10','4.3780e-13')}
def rotation(log):
    new=readballs(log)
    for k,target in tight_values().items():
        lo=max(r[k][0] for r in new)
        hi=min(r[k][1] for r in new)
        check(lo<=hi and lo-abs(lo)*Q('1e-170')<=target<=hi+abs(hi)*Q('1e-170'),k)
    for r in new:
        check(len(r)==242,'rotating rows')
        for m in range(2,21):
            for d in (4,8):
                check(r[f'diag.{m}.IE{d}'][0]>0,'diagonal')
    for row in new:
        check(row['cross.ratio'][1]<Q('.88') and all(row['weight.'+k][0]>0 for k in '124'),'collar comparisons')
        for i,fl in floors.items():
            for j,beta in enumerate((4,8)):
                tag=f'a{i}.IE{beta}.'
                for n,(label,prev) in enumerate([('B','poleFloor'),('U','equatorExtra')]):
                    check(row['new.'+tag+label][0]>Q(fl[2*j+n])>row[tag+prev][1],tag+label)
        for s in ['a25','a50','a70','a90','flatIE4','flatIE8']:
            tag='new.'+s
            check(row[tag+'.gap'][0]>Q('.06') and row[tag+'.trans'][1]<Q('.021') and row[tag+'.error'][1]<Q('.423'),tag)
        for b,f in [(4,'3.6071e-12'),(8,'3.2344e-12')]:check(row[f'new.flatIE{b}.C0'][0]>Q(f),'flat floor')

    return new

def exp_lower(x,n):
    y=Q(1)
    for i in range(n,0,-1):y=1+x*y/i
    return y

def finite_floor(r):
    """Scalar checks of the independent large-separation estimate."""
    b=10**8
    w=Q('.048')
    R=40000
    a=Q('1.01')
    e=Q('2.72')
    require(exp_lower(Q(1),8)+Q(1,8*40320)<e and e**18<b,'log range')
    require(18*(5*w)**2>1 and w*R**2<b,'frequency scale')
    require(exp_lower(Q('5.4'),18)**2>1600*18,'log R')
    # 18 < log(10^8) < 19. Bound sqrt(log b)/b at its maximum.
    require(exp_lower(Q(19),60)>b and Q('4.36')**2>19,'upper log anchor')
    require(40*Q('4.36')/b<Q('.002')**2,'R/b')
    require(32*Q('.002')<1 and a*Q('.998')>1 and 20+48*(1+Q(4,b))<69,'rational metric')
    require(a*(w*(3+Q(23,2))+Q(64,R)**2)<Q('.71'),'inner Riccati')
    require(a*(w*(3+Q(46,64))+Q(1,2))<Q('.69'),'outer Riccati')
    require(3*23+Q(23**2,8)<136 and
            a*a*(9*Q('.65')/25+136*w*w+(3+Q(46,R))*w+Q(1,4))<1,'growth')
    require(69*w/R<4 and 6*(4*e*Q('.037'))**2<1,'exit norm')
    S=Q('.037')*R
    require(S-1/S>2*Q('.0184')*R>2,'singular values')
    require(6*Q(b,40)/Q('4.36')>10 and Q(b,40)/Q('4.36')>Q(5,2) and exp_lower(Q(10),12)>10000,'thermal')
    require((Q('.0184')*Q('.9998'))**2>Q('.00033') and
            Q('.00033')*7/40>8*r['ZERO','2'][0][1]**2*Q('7e-7'),'finite floor')

def interval(s):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s)
    check(m,s)
    a,b,p=map(int,m.groups())
    check(a<=b and 10<=p<=60,'bad endpoints')
    return Q(a,10**p),Q(b,10**p)
def inside(x,l,h):return Q(l)<=x[0]<=x[1]<=Q(h)
def common(x,y):return max(x[0],y[0])<=min(x[1],y[1])
def rational_sign(p,z):
    nu=Q(1,2*(p-1))
    v=t=Q(1)
    for n in range(1,65):
        t*=-z*z/(4*n*(n+nu))
        v+=t
    return (v-t*z*z/(4*65*(65+nu)),v)
def row_check(r):
    check(len(r)==28,'record count')
    pi=r['ROOT',2][0]
    jtable=[l.split()[0] for l in Path('checks/zeros.tsv').read_text().splitlines()]
    for p in range(2,7):
        j,v,l,h,L,H=r['ROOT',p]
        a=Q(jtable[p-2])
        check(j==(a,a+Q('1e-46')),'root')
        v0=Q(Path('checks/zeros.tsv').read_text().splitlines()[p-2].split()[1])
        check(inside(v,v0-Q('5e-10'),v0+Q('5e-10')),'rounded time')
        check(rational_sign(p,j[0])[0]>0>rational_sign(p,j[1])[1],'exact series')
        check(4*pi[0]*v[0]**2<=j[1]**2 and 4*pi[1]*v[1]**2>=j[0]**2 and
              v[1]-v[0]<Q('1e-43') and v[0]>0,'time')
        check(l[1]<j[0]<j[1]<h[0] and h[1]-l[0]<Q('2.01e-36') and L[0]>0>H[1],'ODE sign')
        law,jet,test=r['LAW',p]
        check(inside(law,1-Q('1e-20'),1+Q('1e-20')),'contraction')
        if p==2:
            check(inside(test,'-.010611','-.010610') and jet[1]<0 and jet[0]>-Q('1e-22'),'simple pole')
        else:
            check(test[0]*48*pi[0]<=p*(p-2)<=test[1]*48*pi[1] and inside(jet,test[0]-Q('1e-20'),test[1]+Q('1e-20')),'jet')
    c,rb,R,s,t,loss,S,B,f=r['FLOOR',0]
    check(2*24**2*pi[0]**5*c[0]**2<=1<=2*24**2*pi[1]**5*c[1]**2 and c[0]>0,'asymptotic')
    check(rb[1]<Q('.002') and R[0]>40000 and s[1]<Q('.71') and t[1]<Q('.69') and loss[1]<1 and S[0]>Q('.037') and B[0]>Q('.0184') and f[0]>Q('9e-7'),'floor')
    for lg in (36,60):
        for u in (1,3,7):
            a,b,lim=r['PROFILE',lg,u]
            check(0<a[1]<lim[0]<=lim[1]<b[0] and b[1]-a[0]<Q('0.002' if lg==36 else '0.00002'),'profile')
    for n in (8,64,256):
        for u in (25,100,200):
            a,b,lim=r['STRIP',n,u]
            check(Q('.00033')<a[0]<b[1]<1 and 0<lim[0]<1,'strip')
            if u==200:check(b[1]<lim[0],'finite discrepancy')
            if n==8 and u==200:check(Q('.0768')<a[0]<b[1]<Q('.1045'),'point bounds')
    for d in (4,8):
        flux,F,IR,UV,budget,used,ir=r['FLUX',d]
        lo,hi=('6.6870e-6','6.7352e-6') if d==4 else ('5.0170e-6','5.0534e-6')
        low,high,old=('6.7092e-6','6.7133e-6','6.70e-6') if d==4 else ('5.0338e-6','5.0369e-6','4.99e-6')
        check(inside(flux,low,high) and inside(flux,Q(old)+Q('5e-9'),Q(old)*Q('1.01')),'monopole')
        check(inside(ir,'15.99990','16') and 0<used[0]<budget[1],'trace')
        k=Q(27,32*(32+d))
        cost=16*(k/40000)*(k/40000+k/(2*pi[0]))
        check(inside(IR,cost-Q('2e-18'),cost+Q('2e-18')),'IR cost')
        # t/log(1+t) < 2.34 up to 225/64. exp(-2 pi H/k)<10^-36.
        cap=2*Q('2.34')*(budget[1]-used[0])*16/5+Q('1e-30')
        check(Q('1e-9')<UV[0] and UV[1]<cap and 0<cap<Q('1e-7'),'UV')
        check(Q(lo)<Q(low)<F[0]/(8*pi[1]**2) and (F[1]+cost+cap)/(8*pi[0]**2)<Q(high)<Q(hi),'charged tails')
        check(flux[0]*8*pi[0]**2<=F[0]+Q('1e-16') and
              flux[1]*8*pi[1]**2>=F[1]+IR[1]+UV[1]-Q('1e-16'),'angular factor')

    check(rb[1]<Q('.001311') and R[0]>46324 and s[1]<Q('.67658') and t[1]<Q('.67418')
          and loss[1]<Q('.92158') and S[0]>Q('.04060') and B[0]>Q('.02030'),'sharp constants')
    check((Q('.02030')*Q('.9998'))**2*7>320*pi[1]**2*Q('9e-7'),'final band integral')
    finite_floor({('ZERO','2'):[pi]})

def optics(log):
    check(log.count(' threads=1\n')==1,'thread count')
    rows={256:{},512:{}}
    for line in log.split(' threads=1\n')[1].splitlines():
        name,prec,*q=line.split()
        if name=='FLOOR':key=(name,0)
        elif name=='PROFILE':
            a,b,c=map(int,q[:3]);q=q[3:]
            check((a,b) in {(36,64),(60,256)},'profile grid')
            key=(name,a,c)
        elif name=='STRIP':
            a,b,c=map(int,q[:3]);q=q[3:]
            check(100<c<3000,'steps')
            key=(name,a,b)
        else:
            key=(name,int(q.pop(0)))
            if name=='FLUX':check(q.pop(0)=='60','strips')
        r=rows[int(prec)]
        check(key not in r,'duplicate')
        r[key]=list(map(interval,q))
    for r in rows.values():row_check(r)

    return list(rows.values())

def formal():
    receipt=Path('checks/lean.txt').read_text()
    pin='58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf'
    check(receipt.count(pin)==receipt.count('Lean (version 4.37.1,')==receipt.count('\nCLEAN\n')==2,'toolchain')
    check(not re.search(r'unknown (identifier|constant)|unexpected token|timeout|heartbeats|panic|failed to import|warning:|sorryAx',receipt,re.I),'unexpected diagnostic')
    expected={'jets':24,'sphere':16,'rotation':27,'optics':29,'mixed':1}
    found={}
    for block in receipt.split('MODULE ')[1:]:
        mod=block.splitlines()[0]
        d=Path('formal',mod)
        ok,fail=block.split('CONTROLS_PASS')
        check('error:' not in ok and 'ATTACK_REJECTED' in fail,mod)
        source,=[p for p in d.glob('*.lean') if p.stem not in ('Control','Attack','Inventory')]
        for p in d.glob('*.lean'):
            check(sha(p)+'  '+p.name in ok,p)
            check(not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|implemented_by|sorryAx)\b',p.read_text()),p)
        decl=re.findall(r'^theorem (\w+)',source.read_text(),re.M)
        names=re.findall(r"'(?:Horizon|Interior)\.(\w+)' (?:depends on axioms|does not depend on any axioms)",ok)
        check(decl==names,mod+' inventory')
        for ax in re.findall(r'depends on axioms: \[(.*?)\]',ok):
            check(set(ax.split(', '))<={'propext','Classical.choice','Quot.sound'},ax)
        ranges=[line.split() for line in (d/'ranges.tsv').read_text().splitlines()]
        check([q[0] for q in ranges]==names,mod)
        errors=[int(i) for i in re.findall(r'Attack\.lean:(\d+):\d+: error:',fail)]
        changed=(d/'Attack.lean').read_text()
        control=(d/'Control.lean').read_text()
        for k,i,j in ranges:
            check(any(int(i)<=line<=int(j) for line in errors),k)
        def blocks(s):
            return re.split(r'^theorem (?:test_|reject_)\w+',s,flags=re.M)[1:]
        check(len(blocks(changed))==len(names),mod)
        for a,b in zip(blocks(changed),blocks(control),strict=True):
            ah,ab=a.split(':= by',1)
            bh,bb=b.split(':= by',1)
            check(ab==bb and ah!=bh,mod+' changed proof')
        found[mod]=len(decl)
    check(found==expected,'formal counts')
    print('PASS Lean receipt, 97 declarations by module, controls, axiom inventories and 97 rejected conclusions')

def reduction(logs):
    for s,r,o in zip(sphere(logs['sphere']),rotation(logs['rotation']),optics(logs['optics']),strict=True):
        for d,lo,hi in [(4,'.00042938','.021008'),(8,'.00057273','.036972')]:
            c=Q(3,d+8)
            a,b=o['FLUX',d][0]
            coarse=s[f'IE{d}.monoUpper'][0]
            check(Q(lo)<4*a/c**2 and s[f'IE{d}.upper'][1]+4*(b-coarse)/c**2<Q(hi),'combined total')
    print('PASS both precisions, spherical sums and replacements, all rotating floors, flat profiles, scaling and five clocks')

def rebuild():
    logs={}
    flags=shlex.split(os.environ.get('CPPFLAGS',''))+shlex.split(os.environ.get('LDFLAGS',''))
    with tempfile.TemporaryDirectory() as temp:
        for name in ('sphere','rotation','optics'):
            d=ROOT/'numerics'/name
            file,=d.glob('*.cpp')
            exe=Path(temp)/name
            print('Recomputing',name,flush=True)
            subprocess.run([os.environ.get('CXX','c++'),'-O2','-ftrapv','-std=c++20',*flags,str(file),
                           '-lflint','-lmpfr','-lgmp','-o',str(exe)],check=True)
            logs[name]=subprocess.check_output([exe],cwd=d,text=True)
    reduction(logs)

def main():
    check(sys.argv[1:] in ([],['--rebuild']),'usage: python3 verify.py [--rebuild]')
    inventory()
    formal()
    reduction({n:Path('checks',n+'.txt').read_text() for n in ('sphere','rotation','optics')})
    tokens=list(csv.DictReader(Path('checks/numerals.csv').open()))
    check(len(tokens)>1000 and all(t['source_locations'] and t['evidence'] and
        re.sub(r'\D','',t['pdf_token'])==re.sub(r'\D','',t['source_numerals']) for t in tokens),'numeral crosswalk')
    print('PASS',len(tokens),'recorded PDF token mappings')
    if sys.argv[1:]:rebuild()
if __name__=='__main__':main()
