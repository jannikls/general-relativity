#!/usr/bin/env python3
"""Check the public companion. Use --live to recompile and rerun the integrations."""
from pathlib import Path
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, os, subprocess
from fractions import Fraction as F

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'scripts'))
import re, tempfile
if not __debug__: raise RuntimeError("Run without -O")

def need(ok,why):
    if not ok:
        raise ValueError(why)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def lines(text,key):
    return [s.split() for s in text.splitlines() if s.split()[0]==key]

def one(text,key):
    rows=lines(text,key)
    need(len(rows)==1,'missing or duplicate '+key)
    return rows[0]

def radius(s):
    return F(1,2*10**len(s.split('.')[1]))

def overlap(s,t):
    return abs(F(s)-F(t))<radius(s)+radius(t)

def beta(r):
    D=9*(r-2)**2/4
    Q=(17*r/6-1)/D
    W=5*(r+3)*(r*(6-r)*(2*r+3)*Q-63-r*(27-r))/1728
    return D*W/(r*(6-r)*(13*r-18)/768*((7+(r+6)*Q)/2))

def check_power(r,b):
    # A certified radius cell is carried to the exponent axis at both ends.
    # This consistency check is in addition to the actual Arb corner evaluation.
    tests=[beta(F(r)+s*radius(r)) for s in (-1,0,1)]
    need(min(tests)<F(b)+radius(b) and max(tests)>F(b)-radius(b),'power cell '+r)

def values(run):
    slope_ids=[s.split()[0] for s in (ROOT/'src/data.txt').read_text().splitlines()]
    need(len(slope_ids)==len(set(slope_ids))==18,'input inventory')
    for n in (256,512):
        table=run['table',n]
        box=one(table,'box')
        need(box[1:3]==['279','2304'] and box[5]=='A' and box[8]=='lambda','box coverage')
        need(F(box[6])-radius(box[6])>F('8.169') and F(box[7])+radius(box[7])<F('10.805')
             and F(box[9])-radius(box[9])>F('1.560') and F(box[10])+radius(box[10])<F('1.575'),'box bounds')
        _,a,l,h,p=one(table,'center')
        need((h,p)==('-0.152160133030061018101459161943','-0.337350152029343478277352750414'),'center triple')
        need(overlap(a,'9.459957804166823703746') and overlap(l,'1.5672427382672695918733'),'center')
        _,left,plus=one(table,'S')
        need(F(left)<0<F(plus),'scalar sign')
        _,r,b,d=one(table,'DSZ')
        check_power(r,b)
        need(F(b)+F(d)==1 and r=='2.665722622133357058908','table collision')
        check=run['checks',n]
        need([t[1] for t in lines(check,'algebraic')]==['2.70417331880720891505657737527242',
             '3.19709907598095398609849143522394'],'algebraic radii')
        _,a2,_,nu=one(check,'amplitude')
        need(overlap(a,a2) and abs(F(nu)+F(l)-2)<radius(nu)+radius(l),'changed mesh')
        need(one(check,'simple_S_zero')[1]=='2.640294847052930672429','separate scalar zero')
        need(F(one(check,'g2')[1])>0>F(one(check,'g2')[3]),'misprint')
        need(len(lines(check,'left'))==3 and len(one(check,'entry'))==6,'reference jets')
        rows=lines(run['map',n],'row')
        need(sorted(x[1] for x in rows)==sorted(slope_ids),'slope coverage')
        extra=run['landmarks',n]
        need(one(extra,'table_germ')[-1]=='0.0041348156838572620606166','germ control')
        need(one(extra,'reference')[1:]=='0.26848072161091109197149870 -0.17512670205700585366343703 -0.36597066400340318343582622 -0.52910060378865705877108433 1.56458942838969167837073511 1.34120136052527728373469653'.split(),'reference jets')
        additions=lines(extra,'row')
        need([s[1] for s in additions]==['349','313'],'extra slope inventory')
        rows.extend(additions)
        for s in rows+lines(run['pairs',n],'pair'):
            need(F(s[3])<0 and 1<F(s[4])<2 and 2<F(s[5])<3,'indicial range')
            check_power(s[5],s[6])
        by_id={s[1]:s for s in rows}
        need(by_id['364'][5]=='2.406947629078687452026','reference')
        need(F(by_id['31771147'][6])<1<F(by_id['31771146'][6]),'crossover sides')
        pairs=lines(run['pairs',n],'pair')
        need(len(pairs)==4,'pair count')
        for j in (0,2):
            u,v=pairs[j:j+2]
            need(u[1]==v[1] and F(u[2])<F(v[2]) and (u[-1],v[-1])==('positive','negative'),'distinct roots')
        c=run['cross',n]
        z=one(c,'root')
        need(one(c,'phi')[1:]==['0.025753332809406681180605786','-0.032909195260820463239110542'],'joint origin')
        need(z[-1]=='0.3281835761342976827928022554624137679036326','joint slope')
        need(one(c,'lambda')[1]=='1.58380813606558198357586','joint exponent')
        need(len(z)==7 and z[5].startswith('2.606152561426362407865'),'analytic seam')
        check_power(z[5],one(c,'lambda')[-1])
        need(one(c,'six')[1:]==['17.2617030151','9.608023','lambda','3581.54','3581.55'],'six')
        need(one(run['critical',n],'slope')[1]=='-0.03177114631438591145670254501863090270912425383','matched threshold')
        need('1.45e-48 1.80e-48' in run['critical',n],'strict offsets')
        need('mutations 64' in run['algebra',n] and 'beta < 0.9' in run['barrier',n],'negative controls')
        path=one(run['paths',n],'negative')
        need(' '.join(path[:-1])=='negative traces 22 samples 1 critical strip 1 joint root sections 50 steps' and int(path[-1])>0,'real trace replay')
        grad=run['sensitivity',n]
        need(one(grad,'complex')[1:]==['2^-46','tail','2^39','x^0.985'],'analytic gradient bound')
        for label,estimate in [('Ah','251.6987'),('Ap','24.178')]:
            entry=one(grad,label)
            if n==256:need(entry[1:]==['within','0.1','of',estimate],'coarse gradient')
            else:
                exact={'Ah':'251.698678420554589857751','Ap':'24.177787049566450598486'}
                need(entry==[label,exact[label]] and abs(F(entry[1])-F(estimate))<F('0.001'),'gradient')
    for name in ('map','cross','critical','pairs','paths','landmarks'):
        need(run[name,256].replace(' 256',' 512')==run[name,512],name+' precision')
    with (ROOT/'exploration.csv').open() as fp:
        exploratory=list(csv.DictReader(fp))
    need(len(exploratory)==173 and F(exploratory[-1]['lambda0'])==F('-.001'),'exploratory inventory')
    ids=(ROOT/'scripts/inspire.tsv').read_text().splitlines()
    need(len(set(k.split('\t')[0] for k in ids))==len(ids)==133 and all(k.split('\t')[1]<'2026-12-30' for k in ids),'literature snapshot')
    

def negative(run):
    tests=[('table','8.169091','-1.000000'),('table','2304','2303'),('table','2.66572','2.56572'),
           ('map','row 609','row 608'),('map','0.525689','0.625689'),('pairs','positive','negative'),
           ('cross','3581.54','3580.54'),('critical','1.45e-48','0'),('paths','sections 50','sections 49'),
           ('sensitivity','2^39','2^37')]
    for name,a,b in tests:
        m=dict(run)
        m[name,256]=run[name,256].replace(a,b,1)
        need(m!=run,'mutation absent')
        try:values(m)
        except ValueError:continue
        raise ValueError('accepted changed result '+name+' '+a)
    # Apply the same edit at both precisions so the agreement test cannot catch it.
    for name,a,b in [('cross','0.025753','0.035753'),('cross','0.328183','0.328182'),
                     ('cross','1.583808','1.573808'),('checks','2.704173','2.704174'),
                     ('table','-0.337350','-0.337351')]:
        m=dict(run)
        for bits in (256,512):
            key=name,bits
            need(m[key].count(a)==1,'mutation not unique')
            m[key]=m[key].replace(a,b)
        try:values(m)
        except ValueError:continue
        raise ValueError('accepted paired edit '+a)
    print('Fifteen changed-result controls rejected independently of file hashes')

def seal():
    sums=ROOT/'SHA256SUMS'
    paths=sorted(p for p in ROOT.rglob('*') if p.is_file() and p!=sums)
    need(not any(p.is_symlink() for p in ROOT.rglob('*')),'symbolic link')
    need(''.join(f'{sha(p)}  {p.relative_to(ROOT).as_posix()}\n' for p in paths)==sums.read_text(),'manifest mismatch')
    return len(paths)

def independent(s,n):
    need(s.startswith(f'Arb {n} FLINT ') and s.endswith('verified\n'),'solver output')
    need('cells 5184 A' in s and 'box steps 302' in s,'cover')
    def balls(tag):
        row=next(l for l in s.splitlines() if l.startswith(tag))
        pairs=re.findall(r'\[([-+.\de]+) \+/- ([-+.\de]+)\]',row)
        return [(F(v)-F(e),F(v)+F(e)) for v,e in pairs]
    def bounds(tag,*limits):
        arr=balls(tag)
        for (lo,hi),(a,b) in zip(arr,limits,strict=True):
            need(F(a)<lo<=hi<F(b),tag+' '+str((a,b)))
    bounds('cells',('8.7680','8.769'),('10.177','10.1774'),('1.5623','1.563'),('1.572','1.5724'))
    bounds('inclusion 6',('0','.001'),('.02575333','.02575334'),('-.0329092','-.0329091'))
    bounds('six steps',('17.2617030150','17.2617030152'),('9.6080227','9.6080229'),('2.2451412','2.2451413'),('.05221','.05222'),('3581.54','3581.55'),('5.15','5.16'))
    bounds('right9',('55.28','55.32'),('15.48','15.52'),('1','2'),('2','3'),('-55','-54'),('247','248'))
    bounds('joint',('2.6061525614263624078650','2.6061525614263624078651'),('.32818357','.32818358'),('.86712553','.86712554'),('4.07','4.08'),('12.0542','12.0543'),('1.2055','1.2056'),('-.19183001','-.19183000'),('.19183000','.19183001'))
    for tag,shown in [('A ','9.459957804166823703746'),('collision ','2.665722622133357058908'),('scalar bracket','2.640294847052930672429')]:
        u,v=balls(tag)[0]
        need(F(shown)-radius(shown)<u<=v<F(shown)+radius(shown),tag)
    need(balls('offset 8 ')[0][0]>0>balls('offset 12 ')[0][1],'center offset signs')
    for tag in ('side 1','side -1'):bounds(tag,('8e-49','8.4e-49'))

def offset(s,n):
    need(s.startswith(f'precision {n}\n') and s.endswith('verified\n'),'offset replay')
    need([v[3] for v in lines(s,'offset')]==['.0284005448289','.0293765142864','.0299434568373','.0302293269726'],'offset centers')
    need([int(t[1]) for t in lines(s,'sign')]==[-1,1]*4,'bracket')
    for t in lines(s,'sign'):
        need(F(t[3][1:])*int(t[1])>F(t[5][:-1]),'strict bracket sign')
    need([(z[1],z[5]) for z in lines(s,'offset')]==[(v,'1e-10') for v in ('.03','.01','.003','.001')],'offset inputs')
    lo,hi=lines(s,'sign')[4:6]
    need(F(lo[3][1:])+F(lo[5][:-1])<F('-4.12e-11') and F(hi[3][1:])-F(hi[5][:-1])>F('3.68e-11'),'offset margins')
    need('analytic coefficient [-0.278658' in s and 'published zero S unscaled [-0.01220' in s and 'published six lambda [2848.67' in s,'additional estimates')

def proofs():
    p=ROOT/'lean'
    rec=json.loads((p/'receipt.json').read_text())
    need('4.37.1' in rec['version']['log'] and rec['mathlib']=='58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf','versions')
    for k,v in rec['sha256'].items():need(sha(p/k)==v,k)
    for k,f,count in [('proofs','Certificates.lean',13),('endpoint','Endpoint.lean',1)]:
        src=(p/f).read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        need(len(names)==count and rec[k]['code']==0 and not re.search(r'\b(sorry|axiom|admit|native_decide|unsafe|extern)\b',src),f)
        ans=[]
        for l in rec[k]['log'].splitlines():
            m=re.fullmatch(r"'DSZ\.(\w+)' depends on axioms: \[(.*?)\]",l)
            need(m and set(m[2].split(', '))<={'Classical.choice','propext','Quot.sound'},l)
            ans.append(m[1])
        need(sorted(names)==sorted(ans),'proof inventory')
    need(rec['controls']==dict(code=0,log='') and rec['mutations']['code']==1,'proof controls')
    locations=[int(i) for i in re.findall(r'^Mutations.lean:(\d+):\d+: error',rec['mutations']['log'],re.M)]
    ranges=rec['ranges']
    need(len(ranges)==13 and all(any(a<=j<=b for j in locations) for a,b in ranges.values()),'mutation diagnostics')
    need(all(any(a<=j<=b for a,b in ranges.values()) for j in locations),'extra error')
    print('PASS Lean receipt, 13 original theorems, 13 controls, 13 rejected edits and separate endpoint identity')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--live',action='store_true',help='compile and run interval programs')
    parser.add_argument('--sanitized',action='store_true',help='run with address and undefined behavior sanitizers')
    args=parser.parse_args()
    size=seal()
    rec=ROOT/'records'
    matrix=json.loads((rec/'matrix.json').read_text())
    run={}
    for i in range(1,4):
        for f in (ROOT/'src').glob('*.cpp'):
            name=f.stem
            meta=matrix[str(i)+'/'+name]
            need(set(meta['flags'])=={'release','san'} and '-fsanitize=address,undefined' in meta['flags']['san'],'flags')
            need(meta['architecture']==('Darwin arm64' if i==3 else 'Linux x86_64') and meta['flint']==('3.6.0' if i==3 else '3.0.1'),'platform')
            for k,v in meta['inputs'].items():need(sha(ROOT/'src'/k)==v,k)
            for n in (256,512):
                path=rec/f'{name}-{n}.txt'
                for label in ('release','san'):need(sha(path)==meta['outputs'][f'{label}-{n}'],'transcript')
                run[name,n]=path.read_text()
                need(run[name,n].endswith('verified\n'),'completion')
        data=(rec/f'second-{i}.txt').read_text().split('Arb 512')
        independent(data[0],256)
        independent('Arb 512'+data[1],512)
    need(len(run)==22 and len(matrix)==33,'matrix inventory')
    for n in (256,512):offset((rec/f'offsets-{n}.txt').read_text(),n)
    values(run)
    negative(run)
    proofs()
    for f in ('scripts/exact.py','independent/derive.py','scripts/quantities.py'):
        subprocess.run([sys.executable,'-B',f],cwd=ROOT,env=dict(os.environ,SYMPY_GROUND_TYPES='python'),check=True)
    if args.live or args.sanitized:
        import live
        live.run(args.sanitized)
    need(size==seal(),'changed tree')
    print('PASS', 'live' if args.live or args.sanitized else 'offline',size,'sealed members')
if __name__=='__main__':main()
