"""Re-extract the full printed token sequence, including tables, formulae and figure text.
Run with one PDF filename. Poppler 26.12.0 defines the reference layout.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import subprocess as sp, re, sys, json, hashlib, collections
from decimal import Decimal as D, getcontext, ROUND_CEILING
getcontext().prec=90
assert __debug__
here=Path(__file__).resolve().parent
root=here.parent
e=root/'evidence'
def source(name):return (e/(name+'.txt')).read_text()
def numrow(s):return re.findall(r'[0-9]+(?:\.[0-9]+)*',s)
def extract(pdf):
    def read(opt):return sp.check_output(['pdftotext',opt,str(pdf),'-']).decode()
    text=read('-layout')
    digits=lambda s:collections.Counter(re.findall('[0-9]',s))
    hist=digits(text)
    assert hist==digits(read('-raw'))==digits(' '.join(re.findall('>([^<>]+)</word>',read('-bbox'))))
    page=text.split('\f')
    assert len(page)==36 and not page[-1].strip()
    return page[:-1],hist
# Independently specified editorial data, equation and control parameters.
# Small isolated integers also include signs, powers, labels and tensor indices.
integers={
1:'10 30 640 1939 2026',2:'360',3:'45 50',4:'10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27',
5:'16 25 27 32 125 1331 1536',6:'12 16',7:'11 16 32 103 128',8:'02 10 12 13 15 20 40 195',
9:'02 10 16 28 30 70 640',10:'20',11:'10 11 12 13 14 16',12:'12 13 14 15 16 17 18 19',13:'16 19',14:'16',
16:'10 16 17 19 42',17:'02 10 15 20 26 28 65 76 85 116 144 163 175 215 219 300 640 685 865 2498 5285 6116 30000 32768',
18:'10 11 16 18 20 22 25 32 36 38 39 42 43 54 87 106 1000 46000',19:'10 11 13 20 21 32 768',
20:'10 16 21 29',21:'11 15 22 29 60 2311 5396 12288 46895 47405 87243',22:'12',
23:'10 12 14 28 40 53 64 207 400 600 800 9131',25:'10',
26:'10 11 12 13 14 16 32 44 48 84 160 6096',27:'10 48 64 70 90 96 103 140 200 800 989 1188 2382 6352',
28:'60 140 200 360',29:'16 48 64 801 1001 1600 6400 8000',
30:'10 18 20 32 33 48 64 96 128 160 173 600 800 5100 7300',
31:'12 16 20 32 48 64 103 1600 6400',
32:'10 13 14 16 28 32 45 48 64 90 96 118 127 128 150 201 256 801 1024 1600 3200',
33:'11 17 22 23 30 31 41 45 57 78 86 107 303 640 1013 1032 1331 1536'}
fixed={
1:'0.01',2:'0.0003 0.003 0.01 0.011 0.03',3:'3.2',5:'0.13 0.18 0.26',
7:'0.1 0.2 0.3 3.4 3.8 4.2 4.6',17:'0.0034 0.007 0.1',18:'0.0035 0.149 1.5 9.9442541 0.00341396222',
19:'0.011',20:'0.0054 0.011',21:'0.0033 0.00358 0.0054 0.011 0.019 0.32 0.85 0.99',
22:'0.06 0.08 1.03 1.544',23:'0.001 0.00125 0.01 4.8',
26:'0.0002 0.0004 0.0045 0.006 0.01 0.1 1.1 6.1',27:'0.0004 0.00125 0.00250 0.005 0.006 0.01 0.010 0.012 0.020',
28:'0.00005 0.0002 0.0003 0.0028 0.003 0.0034 0.0037 0.0045 0.006 0.010 0.02 0.030 0.2 0.5 0.75 3.5 4.5 5.3',
29:'0.01 0.53 3.95 4.8',30:'0.01 0.5',31:'0.01 2.8 2.83 2.86 2.89',32:'0.001 0.003 0.010 0.03 0.030 0.5 3.98 4.02',
33:'4.37.1'}
bib=['40 922 1939','154 251 1968','160 859 1970','199 220 1975','229 1098 1979','247 671 1981',
'379 393 2007','127 301 1987','238 1281 1989','625 143 2005','379 573 2007','9804131 1998','83 123007 2011',
'108 1063 1957','19 2125 2002','90 024044 2014','105 061501 2022','114 124028 2026','2612.10179 2026',
'329 787 2014','298 34 1985','298 58 1985','241 1 2021','38 035003 2021','918 48 2021','40 193001 2023',
'2612.26846 2026','66 1281 2017']
def rule(i):
    for j,k in [(2,'overview'),(4,'literature'),(6,'background and local matrix'),(7,'resonance and figure 1'),
                (9,'edge certificate'),(12,'matching equations'),(15,'operator note'),(18,'transfer and winding'),
                (21,'flux comparison'),(23,'warm equilibrium'),(25,'orbit projection'),(27,'frequency grids'),
                (28,'figure 2 and width tests'),(30,'canonical runs'),(31,'figure 3 and fits'),(32,'mechanical records'),
                (33,'formal and replay records'),(35,'conclusion')]:
        if i<=j:return k
def validate(pages):
    lookup={}
    def add(i,t,provenance):lookup[i,str(t)]=provenance
    def fact(i,x,n,src):add(i,format(abs(x),'.%df'%n),src)
    def row(i,items):
        q=' '.join(map(str,items))
        assert q in ' '.join(pages[i-1].replace('−','-').split()),(i,q)
    for i,ls in fixed.items():
        for z in ls.split():add(i,z,rule(i)+' / parameter, label or bound')
    def data(name,tag='roots'):
        return [list(map(float,x.split()[1:])) for x in source(name).splitlines() if x==tag or x.startswith(tag+' ')]
    def mid(tag):
        return D(re.search(re.escape(tag)+r' \[([^ ]+)',source('edge'))[1])
    edge=mid('Lambda_c')
    rc=mid('r_c')
    fact(1,edge,8,'edge');fact(2,rc,5,'edge')
    for v in [rc,edge]: fact(8,v,40,'edge and maximum')
    for k in ['C zero','B zero']:fact(8,mid(k),17,'edge')
    fact(9,mid('p_c'),13,'edge');fact(9,mid('alpha_c'),10,'edge')
    assert mid('D2')>D('.0353')
    add(9,'0.0353','edge / lower bound')
    fact(9,D(re.search(r'log square curvature\n\[([^ ]+)',source('maximum'))[1]),8,'maximum')
    a=D(3)/16;b=-D(1)/128
    p=4+a+b
    fact(7,((-p+(p*p-4*a*b).sqrt())/2).sqrt(),7,'ring polynomial')
    re0,im0=[D(q) for q in re.findall(r'\[([^ ]+) \+/-',source('shot').splitlines()[1])]
    fact(16,re0,42,'shot / input');fact(16,im0,42,'shot / input')
    fact(1,re0*10**6,5,'shot');fact(1,im0,8,'shot')
    assert round(edge/re0)==360
    def complex_record(tag):
        line=next(x for x in source('winding').splitlines() if x.startswith(tag+' '))
        return [D(x) for x in re.findall(r'\[([^ ]+) \+/-',line)[:2]]
    for v in complex_record('secant'):fact(18,v,5,'winding / secant')
    for v in complex_record('determinant'):fact(18,v*10**39,5,'winding / residual')
    for r,scale in zip(source('sensitivity').splitlines(),[1000,100000]):
        fact(19,D(r.split('|F/F\'| = [')[1].split()[0])*scale,2,'sensitivity')
    for v in ['3.95222994566910155890565728969070273795993','0.0035804901391090749943785','0.0035804901391090749943786']:
        add(33,v,'Link and Rate / rational sample')
    assert D('0.0035804901391090749943785')<edge<D('0.0035804901391090749943786')
    for s in source('static').splitlines():
        obj=json.loads(s)
        fact(23,obj['M'],12,'static')
        for k in ['d_check','ann_d','w_check']:
            v=D(str(obj[k]))
            m=v.scaleb(-v.adjusted()).quantize(D('.01'),rounding=ROUND_CEILING)
            add(23,m,'static / outward rounding')
    st=data('refine','static')[-1]
    fact(23,st[2],12,'refine / mass');fact(23,st[-1],5,'refine / compactness')
    density=next(q for q in (root/'transport/static.txt').read_text().splitlines() if q.startswith('0.001 1 '))
    fact(23,float(density.split()[4]),5,'transport/static')
    refinements=data('refine')
    fine=refinements[-1]
    def spline(k):return np.array(data('spline-run-'+str(k),'root')).ravel()[::-1]
    for label,vals in zip(['A','B','C','D','E','Splines'],refinements+[spline(48)]):
        row(27,[label]+['%.8f'%(1000*v) for v in vals])
        for v in vals:fact(27,1000*v,8,'refine or spline / scaled by 1000')
    for i in [1,26]:fact(i,fine[0],7,'refine / leading rate')
    fact(26,fine[0],11,'refine')
    fact(26,float([l for l in source('refine').splitlines() if l.startswith('inner control')][-1].split()[2]),11,'refine / inner control')
    fact(26,(refinements[1][0]-refinements[0][0])*1.e7,1,'refine / displacement')
    for k in [16,32]:fact(27,spline(k)[0],10,'spline')
    phase=np.loadtxt(root/'orbits/contour.csv',delimiter=',')[:,2]
    fact(27,max(abs(np.diff(np.unwrap(phase)))),3,'contour')
    for v in np.loadtxt(e/'profiles.txt')[:,1]:fact(28,v,6,'profiles / figure 2')
    c=data('controls')
    for v in c[1]+c[2]+[c[5][0],c[6][0]]:fact(28,v,8,'controls')
    w=data('widths')
    for v in w[-1][1:]:fact(28,v,8,'widths')
    for k,l in [(30,w[1]),(48,fine),(3,w[-1])]:
        if k!=48:fact(2,l[0],6,'widths')
        fact(28,l[0],10,'widths or refine');fact(28,spline(k)[0],10,'spline')
    def trace(name):
        return np.loadtxt(root/'orbits/evidence'/('' if name.startswith('cold') else 'packet')/(name+'.csv'))[200:]
    def fit(d):
        t=d[:,0];logs=np.log(d[:,1:3])
        b,c=np.polyfit(t,logs,1)
        return b,logs[-1]-logs[0],np.max(abs(logs-np.outer(t,b)-c),axis=0)
    for typ,tag,ns in [('Cold','cold',[20,32,48]),('Warm','warm',[20,32,48,64]),('Off','free',[20,32,48])]:
        for n in ns:
            t=trace(tag+str(n))
            b,g,err=fit(t)
            assert t.shape==(801,5) and t[0,0]==1600 and t[-1,0]==8000
            row(30,[typ,n]+['%.9f'%v for v in b]+['%.4f'%v for v in g])
            for v in b:fact(30,v,9,'canonical trace / regression')
            for v in g:fact(30,v,4,'canonical trace / endpoints')
            if n==64:
                fact(1,g[0],3,'packet/warm64')
                for v in g:fact(29,v,4,'packet/warm64')
            if n==48 and tag!='cold':fact(29,g[0],4,'packet/'+tag+'48')
    for name in ['half32','double32','phase32','basis32']:
        fact(30,fit(trace(name))[0][0],9,'packet / sensitivity')
    a=trace('warm64')
    for j in range(4):fact(31,fit(a[200*j:200*j+201])[0][0],9,'packet/warm64 blocks')
    for x in fit(a)[2]:
        add(31,'%.5f'%(np.ceil(x*1.e5)*1.e-5),'packet/warm64 / upper bound')
    fact(31,(a[-1,1]/trace('warm48')[-1,1]-1)*100,1,'packet / percent change')
    fact(31,np.exp(-6400*(fine[0]-fine[1])),2,'mode separation')
    for first in [0,600]:
        b1,b2,b3=[fit(trace('warm'+str(n))[first:])[0][0] for n in [32,48,64]]
        power=brentq(lambda p:(1.5**p-1)/(1-.75**p)-(b2-b1)/(b3-b2),.5,6)
        limit=b3+(b3-b2)/((64/48)**power-1)
        fact(31,power,2,'Richardson order');fact(31,limit,7,'Richardson slope')
        if first:fact(31,(fine[0]-limit)*100/fine[0],2,'late relative difference')
    fact(32,fit(trace('matched32'))[1][0],6,'packet/matched32')
    def mech(folder,k,n,carrier=14,step='0.5'):
        path=root/'transport'/folder/('w%d_n%d_c%d_q1_dt%s.csv'%(k,n,carrier,step))
        f=np.genfromtxt(path,delimiter=',',names=True)
        return np.array([f[k][200:] for k in ['t','curl','shear','center_curl','jet','jet_scale']]).T
    for k in [0,1,3,10,30]:
        b,g,_=fit(mech('series/data/release',k,32))
        row(32,[('%.3f'%(k/1000) if k else 'Cold')]+['%.8f'%v for v in b]+['%.3f'%v for v in g])
        for v in b:fact(32,v,8,'mechanical / short fit')
        for v in g:fact(32,v,3,'mechanical / short endpoints')
    for n in [32,48,64]:
        b,g,_=fit(mech('long/data/release' if n==32 else 'data/longer',10,n,5,1))
        fact(32,b[0],8,'mechanical / long fit')
        if n==32:fact(32,g[0],6,'mechanical / matched gain')
    fact(32,fit(mech('long/data/release',30,32,5,1))[1][0],3,'mechanical / broad band')
    for v in fit(mech('free/data/release',10,32,5,1))[1]:fact(32,v,3,'mechanical / feedback off')
    for step in (2,.5):fact(32,fit(mech('series/data/release',30,16,14,step))[0][1],8,'mechanical / coarse shear')
    f=mech('data/fine',1,128,14,1)
    fact(32,fit(f)[0][0],8,'mechanical / narrow band')
    fact(32,100*(f[-1,1]/mech('data/fine',1,96,14,1)[-1,1]-1),1,'mechanical / amplitude change')
    for n in [64,128,256]:
        f=mech('high/data/release',0,n,90)
        b=np.polyfit(f[:,0],np.log(abs(f[:,3])),1)[0]
        fact(32,b,10,'mechanical / cold point')
        if n!=128:fact(32,f[-1,4]/f[-1,5],6,'mechanical / jet residual')
    fact(32,fit(f)[0][0],10,'mechanical / cold annulus')
    fact(32,(int(256*float(rc))+.5)/256,9,'cold measurement node')
    fact(32,100*(1-b/float(edge)),4,'cold point deficit')
    return lookup
def ledger(pdf):
    pages,hist=extract(pdf)
    lookup=validate(pages)
    records=['ordinal\tpage\tline\tcolumn\ttoken\timmediate_sign\tbasis\tline_sha256']
    count=0
    references=False
    refdigits=[]
    seen=set()
    for i,pg in enumerate(pages,1):
        for j,line in enumerate(pg.splitlines(),1):
            if i>=34 and re.match(r'\s*\[1\] A\. Einstein',line):references=True
            if i>1 and j==1:assert line.strip()==str(i)
            for m in re.finditer(r'[0-9]+(?:\.[0-9]+)*',line):
                t=m[0]
                if i>1 and j==1: tag='folio'
                elif references:
                    refdigits.append(t);tag='bibliography / reference sequence'
                elif (i,t) in lookup:
                    tag=lookup[i,t];seen.add((i,t))
                elif t in integers.get(i,'').split() or (len(t)==1 and t in '0123456789'):
                    tag=rule(i)+' / integer, index or cross-reference'
                    if t in ['02','103','106','107','303','685','865','1013','1032','6116'] or (t in ['12','20','21'] and i in {6,8,9,10,19,20,22,23,26} and not re.search(r'\.[0-9]+\)',line[m.start()-1:m.end()+1])):
                        tag=rule(i)+' / adjacent math digits'
                    if re.search(r'\([IVX]+\.$',line[:m.start()]):tag='equation or equation reference'
                else:raise AssertionError((i,j,t,line))
                count+=1
                sign=line[m.start()-1:m.start()] if m.start() else ''
                if sign not in ['−','+','-','±']:sign=''
                records.append('\t'.join(map(str,[count,i,j,m.start()+1,t,sign,tag,hashlib.sha256(line.encode()).hexdigest()])))
    ref=[v for j,l in enumerate(bib,1) for v in [str(j)]+l.split()]
    assert refdigits==ref,(refdigits,ref)
    assert seen==set(lookup),sorted(set(lookup)-seen)
    assert count==2079 and sum(hist.values())==4786
    return '\n'.join(records)+'\n'
if __name__=='__main__':
    expected=(here/'tokens.tsv').read_text()
    actual=ledger(sys.argv[1])
    assert expected==actual,'Numeric sequence, location or source line differs'
    print('PASS 2079/2079 tokens, 4786 digit glyphs, 35 pages')
