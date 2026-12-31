"""Trace every numeric occurrence in a Poppler layout extraction to the release records.
Usage: python3 check_numbers.py manuscript.txt path/to/unpacked/source [--write]
"""
from pathlib import Path
import math
import csv
import re
import sys
import io
from collections import Counter
if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
txt=Path(sys.argv[1]).read_text()
src=Path(sys.argv[2])
tex=(src/'manuscript.tex').read_text()
bib=(src/'references.bib').read_text()
pages=txt.rstrip('\f\n').split('\f')
assert len(pages)==31 and '??' not in txt
def rows(s):
    with (root/(s+'.csv')).open() as f:
        return list(csv.DictReader(f))
def read(s):
    return (root/s).read_text()
def nums(s):
    return list(map(float,re.findall(r'[-+]?\d+(?:\.\d+)?(?:e[+-]?\d+)?',s)))
def f(r,k):
    return float(r[k])
def last(s,key):
    return f(rows(s)[-1],key)
# The decimal register is constructed from data, not from the PDF.
expected={}
def add(pg,x,d,ref,scale=1,mode='round',exp=None):
    val=x*scale
    if mode=='up':
        val=math.ceil(val*10**d)/10**d
    if mode=='down':
        val=math.floor(val*10**d)/10**d
    token=f"{val:.{d}f}"
    key=(pg,token)
    expected.setdefault(key,[]).append((ref,format(x,'.16g'),format(scale,'.12g'),mode,exp))
def sci(pg,x,d,ref,mode='round'):
    e=math.floor(math.log10(abs(x)))
    add(pg,x,d,ref,10.**(-e),mode,e)

g=read('gowdy.log').splitlines()
errors=[nums(line.split('[')[1]) for line in g[:6] if '[' in line]
assert len(errors)==4
for i,r in enumerate(errors):
    for j,x in enumerate(r):
        add(13,x,2 if j==0 and i in (0,2) else 3,'gowdy.log test %d component %d'%(i,j),1e11)
for x,d in zip(nums(g[6])[-2:],(8,6)):
    add(13,x,d,'gowdy.log final sign gaps')
assert nums(g[-2])[-2:]==[0,0]
assert max(nums(s)[-1] for s in g if 'momentum' in s)<6e-10
sci(13,max(errors[i][0] for i in (1,3)),1,'gowdy.log wave max','up')
sci(13,max(max(errors[i][1:]) for i in (1,3)),1,'gowdy.log logarithm max','up')
fine=rows('fine')
ind=rows('independent')
final=fine[-1]
def data(n,mu,N,steps):
    return [r for r in ind if tuple(int(r[k]) for k in ('n','mu','N','steps'))==(n,mu,N,steps)]
z=data(3,0,384,128)
for r,k,d in [(final,'B',10),(z[-1],'B',8),(final,'Kratio',8)]:
    add(15,f(r,k),d,('fine.csv' if r is final else 'independent.csv massless')+' t=96 '+k)
for k in ('th_avg','th_sc','K_avg','K_sc'):
    sci(16,f(final,k),10,'fine.csv '+k)
for k,d in [('Jensen',10),('delta',10),('field_gap',5),('cmin',5)]:
    add(16,f(final,k),d,'fine.csv '+k)
assert abs(math.log(f(final,'B'))-f(final,'Jensen')+2*f(final,'delta'))<1e-13
add(16,math.log(f(final,'B')),9,'fine.csv log B')
sl=rows('slice')
point=sl[96]
assert f(point,'x')==1.5
for i in range(4):
    x=f(point,'K'+str(i))
    add(16,(i+1)/10,1,'independent_pde.py probability')
    add(16,x,6,'slice.csv probe K%d'%i,1e7)
    add(16,x*(i+1)/10,6,'slice.csv weighted K%d'%i,1e7)
for k in ('K_avg','K_sc'):
    add(16,f(final,k),6,'fine.csv '+k,1e7)
part=f(point,'K2')*.3
sci(16,part,5,'slice.csv weighted K2')
add(16,part/f(final,'K_avg'),1,'slice.csv branch share',100)
for k in ('B','Kratio'):
    v=[f(r,k) for r in sl]
    for fun in (min,max):
        add(16,fun(v),5,'slice.csv '+fun.__name__+' '+k)
add(16,sum(f(r,'B')<1 for r in sl)/len(sl),1,'slice.csv B below unity',100)
avg=sum(sum(f(r,'K'+str(i))*(i+1)/10 for i in range(4)) for r in sl)
add(16,avg/sum(f(r,'Ksc') for r in sl),5,'slice.csv coordinate integrals')
for n,a,b in [(3,z,fine),(2,data(2,0,384,128),data(2,1,768,128))]:
    for r,s in zip(a[1:],b[1:]):
        assert r['t']==s['t']
        for q,k,d in [(r,'B',6),(s,'B',6),(s,'Kratio',5)]:
            add(17,f(q,k),d,'Fourier CSV n=%d mass=%s t=%s %s'%(n,q['mu'],q['t'],k))
meas=[nums(l)[0] for l in read('independent.log').splitlines() if l.startswith('metric K ratio')]
rf=read('refine.log')
probe=nums(next(l for l in rf.splitlines() if l.startswith('metric K ratio')))
for i,(N,steps) in enumerate([(384,64),(384,128),(768,128),(768,256)]):
    q=data(3,1,N,steps)[-1] if i<3 else final
    name='Fourier %d/%d '%(N,steps)
    add(19,f(q,'B'),10,name+'B')
    add(19,f(q,'Kratio'),8,name+'source K ratio')
    add(19,meas[i] if i<3 else probe[0],8,name+'metric K ratio')
add(19,last('replay/comparison','B'),10,'replay/comparison.csv B')
add(19,last('replay/comparison','K_avg')/last('replay/comparison','K_sc'),8,'replay/comparison.csv K ratio')
sci(19,probe[1],2,'refine.log K difference','up')
diff=abs(meas[1]-f(data(3,1,384,128)[-1],'Kratio'))
sci(19,diff-5e-5,1,'independent.log excess over absolute test')
add(19,abs(meas[3]-f(z[-1],'Kratio')),5,'independent.log massless discrepancy')
add(19,f(z[-1],'Kratio'),0,'independent.csv massless K')
def peaks(log):
    return {k:nums(a) for k,a in re.findall(r"'([^']+)': array\(\[([^\]]+)\]",log)}
for key,pair in peaks(rf).items():
    for value in pair:
        sci(19,value,2,'refine.log '+key,'up')
sci(18,peaks(rf)['hx-J'][0],2,'refine.log momentum','up')
sci(19,peaks(read('alternate.log'))['hx-J'][0],2,'alternate.log momentum')
for r in rows('contrasts')[-3:]:
    for k in ('offset','D0','D1','D2'):
        add(20,f(r,k),5,'contrasts.csv t='+r['t']+' '+k,1e3)
pred=rows('predictions')
for r in pred[5:8]:
    add(20,f(r,'target'),5,'predictions.csv t='+r['t'],1e3)
for i in range(4):
    add(20,f(pred[0],'fit'+str(i)),9,'predictions.csv fit'+str(i))
for r in pred[:5]:
    for k,d,scale in [('target',6,1e3),('prediction',6,1e3),('error',3,1e9)]:
        add(21,f(r,k),d,'predictions.csv t='+r['t']+' '+k,scale)
stats=nums(read('predict.log').splitlines()[0])
for x in stats[:3]:
    add(20,x,8,'predict.log singular values')
sci(20,stats[3],2,'predict.log matrix change')
add(21,stats[4],2,'predict.log noise norm')
add(21,stats[4]*1e-4,4,'predict.log aligned perturbation')
inv=rows('replay/inverse')
add(20,f(inv[1],'cond'),5,'replay/inverse.csv condition')
sci(20,f(inv[1],'matrix_change'),2,'replay/inverse.csv matrix change')
sci(20,max(abs(f(r,'error')) for r in pred[:5]),2,'predictions.csv held max','up')
sci(20,max(abs(f(r,'error')) for r in pred[8:13]),2,'predictions.csv reversed held max','up')
sci(20,max(abs(f(pred[8],'fit'+str(i))-(4-i)/10) for i in range(4)),2,'predictions.csv reversed fit max','up')
add(21,f(inv[0],'sigma_min'),8,'replay/inverse.csv two-pulse contrast')
for r in inv:
    sci(21,f(r,'weight_error'),2,'replay/inverse.csv weight error','up')
window=next(l for l in rf.splitlines() if l.startswith('window ends'))
for x in re.findall(r'np.float64\(([^)]+)\)',window)[1:4:2]:
    add(21,float(x),2,'refine.log sliding window')
brackets=[nums(l) for l in read('rates_check.log').splitlines() if 'adiabatic bracket' in l]
for i,r in enumerate(rows('replay/rates')):
    add(27,f(r,'massless'),8,'replay/rates.csv row %d massless'%(i+1))
    for j,(k,mode) in enumerate([('lower','down'),('upper','up')]):
        add(27,f(r,'linear_massive_'+k),8,'replay/rates.csv row %d '%(i+1)+k,1,mode)
        add(27,brackets[i][j],8,'rates_check.log row %d '%(i+1)+k,1,mode)
bessel=rows('replay/bessel')
for keys,d in [(('phi','u','w','H','logc'),2),(('quad_estimate',),1),(('momentum','gradient'),0)]:
    sci(28,max(f(r,k) for r in bessel for k in keys),d,'replay/bessel.csv '+keys[0]+' group','up')
double=rows('replay/doublet')[0]
for k in ('reference_change','pde_error'):
    sci(29,f(double,k),2,'replay/doublet.csv '+k)
add(29,f(double,'H')-f(double,'h'),5,'replay/doublet.csv H-h')
for r in rows('replay/independent'):
    sci(29,f(r,'max_error'),2,'replay/independent.csv '+r['steps']+' steps')
conv=rows('replay/convergence')
for kind,key in [('time','B')]+[('space',k) for k in ('B','theta2','K','Tyy','momentum','grad')]:
    for n in ('2','3'):
        x=max(f(r,key) for r in conv if r['n']==n and r['kind']==kind)
        sci(29,x,2,'replay/convergence.csv n='+n+' '+kind+' '+key,'up')


# Fixed inputs and bibliographic locators, scoped to their pages.
for pg,vs,ref in [
    (2,'1.5 1.2','Radermacher section and theorem'),
    (2,'4.2 4.5 4.7','Cui section and equations'),
    (13,'4.2','Cui section'),
    (12,'5.4 -2.8 0.53 0.063 1.8','pulse definition and half-width'),
    (13,'0.22 0.15','gowdy_check.py wave data'),
    (14,'0.05 0.1 0.15','figures.py vertical ticks'),
    (15,'0.53 0.467 0.404 1.8 -2.8','three-pulse specialization'),
    (29,'0.8','replay/massive_benchmark.py velocity'),
    (28,'0.07 0.22 0.13 0.08 0.3 0.8 1.1','replay/verify_all.py and massive_benchmark.py')]:
    for v in vs.split():
        expected.setdefault((pg,v),[]).append((ref,v,'1','fixed',None))
for pg in (12,15,16,17,18,19,20,21):
    expected[pg,'1.5']=[('probe at 12/8','1.5','1','fixed',None)]
assert [round(.53-.063*i,3) for i in range(3)]==[.53,.467,.404]
ids=re.findall(r'arXiv:([^\s}]+) \((\d+)\)',bib)
assert len(ids)==20 and all('arXiv:'+i in txt for i,y in ids)
bibtokens=set(sum(([i.split('/')[-1],y] for i,y in ids),[]))
assert len(re.findall(r'@misc\{',bib))==22
# Physical row checks tie a value to the right time, column and sign.
def sequence(pg,values):
    pat=r'\s+'.join(map(re.escape,values))
    assert re.search(pat,pages[pg-1].replace('−','-')),values
for i in range(1,9):
    vs=[str(i*12)]
    for n,a,b in [(3,z,fine),(2,data(2,0,384,128),data(2,1,768,128))]:
        vs.extend([format(f(a[i],'B'),'.6f'),format(f(b[i],'B'),'.6f'),format(f(b[i],'Kratio'),'.5f')])
    sequence(17,vs)
for r in rows('contrasts')[-3:]:
    sequence(20,[format(f(r,'D'+str(i))*1000,'.5f') for i in range(3)])
for r in pred[:5]:
    sequence(21,[str(int(float(r['t']))),format(f(r,'target')*1e3,'.6f'),
                format(f(r,'prediction')*1e3,'.6f'),format(f(r,'error')*1e9,'+.3f')])
for i,r in enumerate(rows('replay/rates')):
    vs=[format(f(r,'massless'),'.8f')]
    for x,y in [(f(r,'linear_massive_lower'),f(r,'linear_massive_upper')),brackets[i]]:
        vs += [format(math.floor(x*1e8)/1e8,'.8f'),format(math.ceil(y*1e8)/1e8,'.8f')]
    sequence(27,vs)
fixed_integers={
    '00':'frame 00','01':'frame 01','0101':'Riemann 0101','2323':'Riemann 2323',
    '103':'10 cubed display scale','109':'10 to power 9 display scale',
    '853':'DOP853','97':'area at 96','2026':'manuscript date'}
for k in (45,60,180,270,490):
    fixed_integers[str(k)]='independent_pde.py time differences'
for k in (36,48):
    fixed_integers[str(k)]='massive_benchmark.py decimal precision or scheduled time'
for k in (32,64,128,192,256,288,384,576,768,1024,1152,1536,3072,4096,6144):
    fixed_integers[str(k)]='mesh, solver or series control in supplied programs'
for k in (12,24,36,48,60,72,84,96):
    fixed_integers[str(k)]='samples in replay and Fourier tables or exact coefficient'
for k in (0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31):
    fixed_integers.setdefault(str(k),'equation constants or component indices in manuscript.tex')
assert all(str(i) in tex for i in (12,24,36,48,60,72,84,96,97,128,192,256,288,384,576,768,1152,1536,3072,4096,6144))
# Additional row and sign checks, including controls and scale information.
assert '5 × 10−5' in pages[18] and '2 × 10−4' in pages[18] and '2 × 10−5' in pages[18]
for i,r in enumerate(errors):
    sequence(13,[str(64 if i%2==0 else 128)]+[
        format(x*1e11,'.2f' if j==0 and i in (0,2) else '.3f') for j,x in enumerate(r)])
for i in range(4):
    x=f(point,'K'+str(i))
    sequence(16,[format((i+1)/10,'.1f'),format(x*1e7,'.6f'),format(x*(i+1)*1e6,'.6f')])
for i,(N,steps) in enumerate([(384,64),(384,128),(768,128),(768,256)]):
    q=data(3,1,N,steps)[-1] if i<3 else final
    sequence(19,[str(N),str(steps),format(f(q,'B'),'.10f'),format(f(q,'Kratio'),'.8f'),
        format(meas[i] if i<3 else probe[0],'.8f')])
assert '1152' in pages[18] and '0.9877520287' in pages[18]
assert '12' in read('independent_pde.py') and '1.5' in read('independent_pde.py')
assert '0.15' in tex and '.15' in read('gowdy_check.py')
assert len(rows('slice'))==768 and len(rows('wave'))==384
assert max(int(r['fine']) for r in conv)==1152
assert {(int(r['N']),int(r['steps'])) for r in ind+fine}=={(384,64),(384,128),(768,128),(768,256)}
assert set(int(float(r['t'])) for r in fine)==set(range(0,97,12))
assert set(int(r['steps']) for r in rows('replay/independent'))=={768,1536,3072,6144}
assert all(op in read('independent_pde.py') for op in ('45*','270*','490*','180*','60*'))
assert 'homogeneous' in read('verify_4d_ekg.py') and 'PASS' in read('symbolic.log')
assert 'All checks passed' in read('replay/verification.log')
assert 'PASS' in read('replication.log')
# Check complete equation sequences and all in-text numerical references.
eqtags=re.findall(r'\(([IVX]+|[AB])\.(\d+)\)',txt)
for sec in set(s for s,n in eqtags):
    tags={int(n) for s,n in eqtags if s==sec}
    assert tags==set(range(1,max(tags)+1)),(sec,tags)
marks=set(map(int,re.findall(r'\[(\d+)\]',txt)))
assert set(range(1,23))<=marks
pat=re.compile(r'[0-9]+(?:\.[0-9]+)?')
ledger=io.StringIO()
out=csv.writer(ledger,lineterminator='\n')
out.writerow(['page','line','column','token','class','evidence','original','multiplier','rule','context'])
counts=Counter()
used=Counter()
problems=[]
for pg,page in enumerate(pages,1):
    for ln,line in enumerate(page.splitlines(),1):
        for m in pat.finditer(line):
            token=m.group()
            p=line[:m.start()]
            suffix=line[m.end():]
            sign='-' if p.endswith(('−','-')) else ''
            key=(pg,sign+token)
            label=''
            info=(token,'1','exact')
            if ln==1 and pg>1 and token==str(pg) and line.strip()==token:
                kind,label='page','page sequence'
            elif pg>=30 and token in bibtokens:
                kind,label='reference','references.bib'
            elif re.search(r'\(([IVX]+|[AB])\.$',p) and suffix.startswith(')'):
                kind,label='equation','section sequence'
            elif p.endswith('[') and suffix.startswith(']') and int(token)<=22:
                kind,label='citation','numbered bibliography'
            elif ('.' in token or (token=='84' and p.endswith('near ')) or
                  (pg==28 and token=='8' and suffix.startswith(' × 10'))):
                if pg in (14,28):
                    key=(pg,token)
                if key not in expected:
                    problems.append((pg,ln,key,line))
                    continue
                entries=expected[key]
                label,x,scale,mode,e=entries[min(used[key],len(entries)-1)]
                used[key]+=1
                info=(x,scale,mode)
                kind='input' if mode=='fixed' else 'measurement'
                if e is not None and not re.match(r'\s*(?:×\s*)?10\s*'+str(e)+r'(?!\d)',suffix.replace('−','-')):
                    problems.append(('exponent',pg,ln,key,e,line))
            elif token in fixed_integers:
                kind,label='integer',fixed_integers[token]
                if pg==3 and token in ('11','12','13','14'):
                    kind,label='citation','paired citation in bibliography'
                elif pg==9 and token in ('00','01','11','22','23','0101','2323'):
                    kind,label='component','verify_4d_ekg.py frame and bivector indices'
                elif pg==9 and token=='20':
                    kind,label='component','plane tensor or auxiliary operator indices'
                elif pg in (1,2) and token in ('26','31','2026'):
                    kind,label='date','dated heading or companion manuscript'
                elif pg==29 and token in ('36','48'):
                    kind,label='input','massive_benchmark.py working precision'
                elif pg in (26,27) and token in ('12','16','32','256','4096','1024'):
                    kind,label='input','rates.py and rates_check.py'
                elif pg in (14,17,18) and ln<18:
                    kind,label='figure','figures.py axes and display factors'
                elif token in ('853','768','1152','256','128','192','288','384','576','1536','3072','6144','64'):
                    kind='input'
                elif token in ('103','109'):
                    kind='power'
                elif token in ('84','96','97','72','48','36','24','60','12') and pg>=11:
                    kind,label='protocol','pulse period, sample or area, see Fourier and stencil tables'
                elif pg<=4 and token in ('11','12','13'):
                    kind,label='reference','Radermacher evolution equation numbers'
                elif pg>=30 and token in ('13','2'):
                    kind,label='reference','review volume and article number'
                if re.search(r'10\s*−$',p):
                    kind,label='power','negative exponent in displayed formula'
            else:
                problems.append((pg,ln,key,line))
                continue
            counts[kind]+=1
            out.writerow([pg,ln,m.start()+1,token,kind,label,*info,'... '+line[max(0,m.start()-18):m.end()+18].strip()])
for key,entries in expected.items():
    if used[key]<len(entries):
        problems.append(('absent',key,entries))
for problem in problems:
    print(problem)
print(dict(counts))
print('classified, extracted, discrepancies',sum(counts.values()),len(pat.findall(txt)),len(problems))
assert not problems and sum(counts.values())==len(pat.findall(txt))
dest=root/'records'/'numbers.csv'
if '--write' in sys.argv:
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(ledger.getvalue())
else:
    assert dest.read_text()==ledger.getvalue(),'Different token ledger. Check the extraction version and documents.'
print('PASS')
