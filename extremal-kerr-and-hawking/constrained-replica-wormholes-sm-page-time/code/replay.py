"""Check interval records and proofs, or run the final Arb programs from wave records."""
from pathlib import Path
import csv, hashlib, io, os, re, sys, tempfile, subprocess as sp
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
import identities, geometry
from lean.mutations import CHANGES, test_cases
getcontext().prec = 130
ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
BITS = (256,512)
def must(test,why):
    if not test: raise ValueError(why)
def digest():
    files = sorted(p for p in ROOT.rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    return ''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(ROOT).as_posix()}\n' for p in files)
def blocks(text):
    rows = {}
    for line in text.splitlines():
        line=line.replace("_barrier_","_barrier")
        if line.startswith('RUN '):
            key = tuple(map(int,line.split()[1:]))
            must(key not in rows,key)
            row=rows[key]={}
        else:
            m=re.fullmatch(r'(\w+) \[(-?\d+),(-?\d+)\]e-72',line)
            must(m and m[1] not in row and int(m[2])<=int(m[3]),line)
            row[m[1]]=int(m[2]),int(m[3])
    return rows
def data(name):
    return blocks(Path('records',name+'.txt').read_text())
def overlap(a,b):
    must(set(a)==set(b),'record keys')
    for k in a:must(max(a[k][0],b[k][0])<=min(a[k][1],b[k][1]),k)
def dec(pair): return tuple(D(a)/10**72 for a in pair)
def read(name):
    with open(name) as f:return list(csv.reader(f))[1:]
modes={(int(s),int(l.rstrip('+')),k):(a,b) for s,l,k,a,b in read('inputs/modes.csv')}
rates={(s,k):(a,b) for s,k,a,b in read('inputs/rates.csv')}
def jobs(m):return [(s,l) for s in (0,1,2,4) for l in range(s//2,m+1)]
def wavecheck(rows,m):
    must(set(rows)=={(b,s,l) for b in BITS for s,l in jobs(m)},'angular coverage')
    for s,l in jobs(m):
        overlap(rows[256,s,l],rows[512,s,l])
        for b in BITS:
            r=rows[b,s,l]
            keys={k+'_'+v for k in ('P','S') for v in cuts(l)}
            if l<10:
                keys.add('nodes')
                must(r['nodes'][0]>0,'node count')
                if m==10:
                    keys.update(p+'_'+str(i) for i in [1,5,12,23] for p in (['T','Z'] if s==4 else ['T']))
            must(set(r)==keys,(s,l))
def cuts(l):
    return ['band','IR','UV'] if l<10 else ['infinite']+['barrier'+str(i) for i in range(10,44)]
def reference(b):
    ans=[]
    for s,l in jobs(10):
        for v in cuts(l):
            for k in ['P','S']:
                key=k+'_'+v
                x,y=waves[b,s,l][key]
                ans.append(f'{s}_{l}_{key} {x} {y}')
    return '\n'.join(ans)+'\n'
def inputs(b):
    r=radial[b,]
    ans=[f"GPY {r['k_low'][0]}e-72 {r['k_high'][1]}e-72"]
    for k in ['P','S','beta','page']: ans.append(k+' '+' '.join(rates['smg',k]))
    for s,l in jobs(10):
        prefix=f'{s}_{l}_'
        for k in ['P','S']:ans.append(prefix+k+' '+' '.join(modes[s,l,k]))
        if l<8:
            for v in cuts(l):
                for k in ['P','S']:
                    key=k+'_'+v
                    x,y=bands[b,s,l][key]
                    ans.append(f'{prefix}{key} {x}e-72 {y}e-72')
    return '\n'.join(ans)+'\n'
def checkref(b,row):
    for (s,l,k),pair in modes.items():
        overlap({k:dec(row[f'mode_{s}_{l}_{k}'])},{k:tuple(map(D,pair))})
    for (s,k),pair in rates.items():
        overlap({k:dec(row[s+'_'+k])},{k:tuple(map(D,pair))})
    for s,l in jobs(10):
        for k in ('P','S'):
            v=[dec(waves[b,s,l][k+'_'+c]) for c in cuts(l)]
            lo,hi=dec(row[f'mode_{s}_{l}_{k}'])
            must(lo<=(v[0][0] if l<10 else 0) and sum(t[1] for t in v)<=hi,(s,l,k))
def checkproof():
    src=Path('lean/Replica.lean').read_text()
    must(not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|partial)\b',src),'Lean source')
    log=Path('records/proofs.txt').read_text()
    must('version 4.37.1,' in log and '58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf' in log,'Lean version')
    ok,bad=log.split('TESTS\n')
    must('PROVED\n' in ok and 'error:' not in ok and 'warning:' not in ok and 'sorryAx' not in ok,'theorem error')
    axioms=re.findall(r"'Replica\.(\w+)' depends on axioms: \[(.*?)\]",ok)
    must([n for n,_ in axioms]==list(CHANGES),'axioms coverage')
    must(all(set(a.split(', '))<={'propext','Quot.sound','Classical.choice'} for _,a in axioms),'axioms')
    errors=[int(x) for x in re.findall(r'Attack.lean:(\d+):\d+: error:',bad)]
    must(not re.search(r'unknown (identifier|constant)|timeout|maximum heartbeats|unexpected token|failed to synthesize',bad,re.I),'environmental failure')
    for name,(i,j) in test_cases(src)[1].items(): must(any(i<=x<=j for x in errors),name)
    must(bad.endswith('REJECTED\n'),'negative tests')

def gpy(row):
    must(set(row)=={'k_low','k_high','y_low','dy_low','y_high','dy_high','lambda_GM2'},'GPY coverage')
    for k in ('y','dy'):
        must(row[k+'_low'][1]<0<row[k+'_high'][0],'shooting signs')
    a,b=row['k_low'][0],row['k_high'][1]
    must(0<b-a<4*10**45 and 76765*10**67<a<b<76767*10**67,'threshold')
    l,u=row['lambda_GM2']
    must(4*l<=-b<-a<=4*u and u-l<10**46,'GPY units')
    must(all(t.quantize(D('1e-23'))==D('-0.19191426252302510733600') for t in dec((l,u))),'GPY precision')
def compare(bits,row):
    # Re-sum integer endpoints and independent Decimal evaluations of derived results.
    values={k:(D(a),D(b)) for k,a,b in (s.split() for s in inputs(bits).splitlines())}
    def contains(key,a,b=None):
        l,h=dec(row[key])
        must(l<=a and (a if b is None else b)<=h, (key,l,h,a,b))
    low=high=D(0)
    for s,weight in [(0,4),(1,90),(2,24),(4,2)]:
        lo=hi=D(0)
        for j in range(s//2,11):
            tag=f'{s}_{j}_S'
            if j<8:
                a,b=values[tag+'_band']
                lo+=a
                hi+=b+values[tag+'_IR'][1]+values[tag+'_UV'][1]
                must(0<a<=b<values[tag][0],tag)
            else:hi+=values[tag][1]
        contains('S2_spin'+str(s),lo,hi)
        low+=weight*lo
        high+=weight*hi
    contains('S2',low,high)
    pi=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647')
    p0,p1=values['P']
    k0,k1=low/(4*pi*p1),high/(4*pi*p0)
    contains('k2',k0,k1)
    must(0<k0<=k1<values['beta'][0],'entropy order')
    def mid(t):return sum(t)/2
    k=mid([k0,k1])
    s=k/mid(values['beta'])
    rad=2/D(3).sqrt()
    cost=16*rad/3-2
    x=3*(2+s)/16
    def age(k,c):return 1-((k/(k+c))**3).sqrt()
    for key,v in {
        'I_Schwarzschild':pi,'I_GS_full':3*pi*pi/4,'I_thermal_flux':4*pi*pi,
        'stable_x_min':rad,'stable_cost_min':cost,'formal_x_at_page':x,
        'formal_a1_at_page':3*x*x/4-1,
        'formal_a2_at_page':3*x*x-1,'formal_a3_at_page':27*x*x/4-1,
        'robust_gap':16*(D(2)/3).sqrt()/3-4,
        'Bose_S2_quarter':(D(3)/2).ln(),'Fermi_S2_quarter':(D(8)/5).ln(),'stability_gap_at_page':cost-s,
        'page2_area':age(k,1),'page1':age(mid(values['beta']),1),'page2_over_B':s,
        'earliest_stable_exchange':age(k,cost),'equal_mass_exchange':age(k,6),
        'S1_over_B_at_equal_mass_exchange':6/s,'a1_equal_mass':D(11)/16,
        'Delta_Euler':-128*pi*pi,'Delta_Weyl_equal_mass':(D(1024)/27-128)*pi*pi,
        'GPY_flip_c_G_over_R2':1/(32*pi*mid(values['GPY'])),
        'charged_I2':6*pi,'I_three':12*pi*D('1.00005')+pi
    }.items():contains(key,v)
    must(sum(2 for j in range(1,5) if 3*j*j*x*x<4)==4,'shape count')
    must(dec(row['page1'])[1]<dec(row['page2_area'])[0]<dec(row['earliest_stable_exchange'])[0]<dec(row['equal_mass_exchange'])[0],'order')
def table(first):
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(['quantity','lower','upper'])
    for prog,data in first.items():
        for key,(a,b) in data.items():
            digits=32 if prog=='gpy' else 24
            lo,hi=dec((a,b))
            w.writerow([key,lo.quantize(D(1).scaleb(-digits),rounding=ROUND_FLOOR),hi.quantize(D(1).scaleb(-digits),rounding=ROUND_CEILING)])
    return buf.getvalue()
def cubic_check(radial):
    sections=Path('records/cubic.txt').read_text().split('BITS ')[1:]
    must(len(sections)==2,'independent spectra')
    for b,part in zip(BITS,sections):
        lines=part.splitlines()
        must(int(lines[0])==b and D(lines[1].split()[1])=={256:44,512:49}[b],'second mesh')
        aux={k:(D(m)-D(r),D(m)+D(r)) for k,m,r in re.findall(r'^(\w+) \[(\S+) \+/- (\S+)\]$',part,re.M)}
        r=radial[b,]
        common={k:dec(v) for k,v in r.items()}
        overlap(common,{k:aux[k] for k in common})
        must(common['k_low'][1]<aux['lo'][0]<aux['hi'][1]<common['k_high'][0],'nested k')
        for s in ['Y','D']:must(aux['left'+s][1]<0<aux['right'+s][0],'cubic signs')
        must(aux['lambda_GM2'][0]<=-aux['hi'][1]/4<=-aux['lo'][0]/4<=aux['lambda_GM2'][1],'second units')
def printed(official):
    values=dict(official)
    for (m,k),v in rates.items():
        if m=='smg':values[m+'_'+k]=tuple(map(D,v))
    rows=read('records/printed.csv')
    must(len(rows)==65 and sum(int(z[-1]) for z in rows)==71,'published decimals')
    for k,rule,exponent,word,l,h,n in rows:
        a,b=(x*D(10)**int(exponent) for x in values[k])
        v=D(word)
        must((a,b)==(D(l),D(h)) and int(n)>0,k)
        if rule=='nearest':must(a.quantize(v)==b.quantize(v)==v,k)
        elif rule in ('representative','exact'):must(a<=v<=b,k)
        elif rule=='lower':must(v<=a,k)
        elif rule=='upper':must(b<=v,k)
        else:raise ValueError(rule)


def execute(name,work):
    flags=['-I'+str(ROOT/'cpp'),'-std=c++20']
    if sys.platform=='darwin':flags+=['-I/opt/homebrew/include','-L/opt/homebrew/lib','-Wno-deprecated-declarations','-Wno-deprecated-literal-operator']
    cmds=[]
    for opts,target in [(['-O3','-DNDEBUG'],'fast'),(['-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all','-ftrapv','-fno-omit-frame-pointer'],'safe')]:
        exe=str(work/target)
        sp.run([os.environ.get('CXX','clang++'),*flags,*opts,str(ROOT/f'cpp/{name}.cpp'),'-lflint','-lmpfr','-lgmp','-o',exe],check=True)
        cmds.append(exe)
    output=''
    for b in BITS:
        if name=='check':(work/f'input{b}').write_text(inputs(b))
        def run(exe):
            return sp.run([exe,str(b)],cwd=work,input=reference(b) if name=='sum' else '',text=True,stdout=sp.PIPE,check=True).stdout
        x,y=map(run,cmds)
        must(x==y,'sanitizer comparison')
        output+=f'RUN {b}\n'+x
    if name=='check':
        for k in ['0_0_S_band','1_0_S_IR','2_1_S_UV','4_10_S','page']:
            s=inputs(256)
            (work/'input256').write_text(re.sub('^'+k+' .*$', 'page 0.51 0.51' if k=='page' else '',s,flags=re.M))
            a=sp.run([cmds[0],'256'],cwd=work,text=True,capture_output=True)
            must(a.returncode==1 and a.stderr.strip()==('reference rates' if k=='page' else 'coverage'),k)
            print('rejected',k,file=sys.stderr)
    return output
def get(name):
    if '--build' not in sys.argv:return data(name)
    with tempfile.TemporaryDirectory() as w:
        content=execute(name,Path(w))
    row=blocks(content)
    if '--save' in sys.argv:Path('records/'+name+'.txt').write_text(content)
    else:
        for b in BITS:overlap(data(name)[b,],row[b,])
    return row
if __name__=='__main__':
    if '--save' not in sys.argv:must(Path('SHA256SUMS').read_text()==digest(),'inventory')
    checkproof()
    identities.run()
    geometry.run()
    geometry.budget_tests()
    sp.run([sys.executable,'-B','fields/derive.py'],check=True)
    f=Path('cpp/flux.hpp').read_text()
    i=f.index('    if(fd){',f.index('arb_poly_mullow(p.v,x.v,n.v'))
    j=f.index('    auto integral=',i)
    must(f[:i]+Path('cpp/purity.inc').read_text()+f[j:]==Path('cpp/purity.hpp').read_text(),'entropy kernel')
    waves=data('reference')
    bands=data('bands')
    wavecheck(waves,10)
    wavecheck(bands,7)
    radial=get('gpy')
    sums=get('sum')
    agg=get('check')
    for record in [radial,sums,agg]:
        must(set(record)=={(b,) for b in BITS},'precision')
        overlap(record[256,],record[512,])
    for b in BITS:
        gpy(radial[b,])
        checkref(b,sums[b,])
        compare(b,agg[b,])
    official={name:(D(lo),D(hi)) for name,lo,hi in read('results.csv')}
    if "--save" not in sys.argv:
        primary={k:data(k)[256,] for k in ("gpy","check")}
        must(table(primary)==Path("results.csv").read_text(),"outward rounding")
    cubic_check(radial)
    printed(official)
    for b in BITS:
        merged=radial[b,]|agg[b,]
        overlap(official,{k:dec(v) for k,v in merged.items()})
    print('PASS 37 reference waves and four angular tails, 29 purity waves, two precisions, radial bracket,',len(official),'quantities, 30 proofs and 40 changes')

