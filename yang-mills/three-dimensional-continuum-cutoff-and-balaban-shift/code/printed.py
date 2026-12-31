"""Verify every visible numeric run. Supply the rebuilt directory or the two public files."""
import re, json, subprocess, sys, tarfile, io, hashlib, csv
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
import xml.etree.ElementTree as ET
import verify
assert __debug__
root=Path(__file__).resolve().parent
def readpdf(data,*args):
    return subprocess.check_output(['pdftotext',*args,'-','-'],input=data).decode()
def terms(x):return re.findall(r'\d+(?:\.\d+)*',x)
def digits(x):return Counter(re.findall(r'\d',x))

def expected(files):
    s=files['manuscript.tex'].decode().split(r'\begin{document}')[1]
    labels=json.loads(Path('records/references.json').read_text())
    bib=files['manuscript.bbl'].decode().split('{99}',1)[1]
    cites={k:str(i+1) for i,k in enumerate(re.findall(r'\\bibitem\{(.*?)\}',bib))}
    s=re.sub(r'\\(?:eq)?ref\{([^}]+)\}',lambda m:' '+labels[m[1]]+' ',s)
    def cite(m):
        vals=[cites[v] for v in m[1].split(',')]
        if len(vals)>2:assert vals==['6','7','8']
        return ' '+' '.join(vals if len(vals)<3 else [vals[0],vals[-1]])+' '
    s=re.sub(r'\\cite\{([^}]+)\}',cite,s)
    s=re.sub(r'\\(ku|one)(?![a-zA-Z])',' 1 ',s)
    s=re.sub(r'\\(?:t)?frac(\d)(\d)',r' \1 \2 ',s)
    bib=re.sub(r'\\href\{[^}]+\}', '',bib)
    bib=re.sub(r'\\bibitem\{([^}]+)\}',lambda m:' '+cites[m[1]]+' ',bib)
    result=[]
    theorem=figure=0
    for part in s.split(r'\section{'):
        extra=[]
        for f in re.findall(r'\\includegraphics\[.*?\]\{(.*?)\}',part):
            figure+=1
            extra+=[figure]+terms(readpdf(files[f],'-raw'))
        part=re.sub(r'\\includegraphics\[.*?\]\{.*?\}','',part)
        n=part.count(r'\begin{equation}')
        for env in re.findall(r'\\begin\{align\}(.*?)\\end\{align\}',part,re.S):
            outer=re.sub(r'\\begin\{cases\}.*?\\end\{cases\}', '',env,flags=re.S)
            n+=1+outer.count(r'\\')
        extra.extend(range(1,n+1))
        for _ in re.findall(r'\\begin\{(?:theorem|proposition|lemma)\}',part):
            theorem+=1
            extra.append(theorem)
        if 'sec:verification' in part and 'Verification and scope' in part:extra.append(1)
        result.append(Counter(terms(part)+list(map(str,extra))))
    result.append(Counter(terms(bib)))
    return result

def verify_text(pdf,files):
    raw=readpdf(pdf,'-raw')
    layout=readpdf(pdf,'-layout')
    plain=readpdf(pdf)
    boxes=ET.fromstring(readpdf(pdf,'-bbox'))
    boxed=[' '.join(w.text or '' for w in p.findall('.//{*}word')) for p in boxes.findall('.//{*}page')]
    assert len(boxed)==33
    texts=[x.split('\f')[:-1] for x in [raw,layout,plain]]
    assert all(len(x)==33 for x in texts)
    assert '7→' not in raw
    for pp in zip(*texts,boxed):
        assert all(digits(v)==digits(pp[0]) for v in pp)
    assert Counter(terms(plain))==Counter(terms(layout))
    want=expected(files)
    section=-1
    names=['Front']+'I II III IV V VI VII VIII IX X XI XII'.split()+['Appendix','Bibliography']
    got=[Counter() for v in names]
    ledger=io.StringIO()
    out=csv.writer(ledger,delimiter='\t',lineterminator='\n')
    out.writerow(['page','line','column','section','extracted','source_units','context'])
    for page,text in enumerate(texts[0],1):
        for line_num,line in enumerate(text.split('\n'),1):
            if re.match(r'^(?:[IVX]+\. [A-Z]|Appendix A:|\[1\] K. G. Wilson)',line):
                section+=1
            for m in re.finditer(r'\d+(?:\.\d+)*',line):
                val=m.group()
                units=[val]
                ispage=(page>1 and line_num==1)
                if ispage:
                    assert str(page)==val
                else:
                    # Poppler joins a base and its exponent and the two bold ones.
                    if val in ['403','323','220']:
                        units={'403':['40','3'],'323':['32','3'],'220':['2','20']}[val]
                    elif val=='23' and ('axial 23' in line or 'links of a 23' in line):
                        units=['2','3']
                    elif val=='11' and '11t/3' in line:units=['1','1']
                    got[section+1].update(units)
                out.writerow([page,line_num,m.start()+1,'Page' if ispage else names[section+1],val,' '.join(units),line])
    for name,w,g in zip(names,want,got,strict=True):
        assert w==g,(name,'missing',w-g,'extra',g-w)
    # In reading order additional subscripts, powers and small fractions touch.
    norm=Counter(terms(layout))
    for a,b,n in [('02','0 2',3),('20','2 0',2),('22','2 2',3),('12','1 2',2),
                  ('32','3 2',3),('23','2 3',1),('38','3 8',1)]:
        norm[a]-=n
        norm.update(b.split()*n)
    assert norm==Counter(terms(raw))
    assert len(terms(raw))==1884 and len(terms(plain))==1869
    assert sum(map(lambda x:sum(x.values()),got))+32==1895
    print('All 1884 raw numeric runs accounted for in 1895 source units')
    print('All 1869 reading-order and layout runs agree. Four extraction modes agree on every page digit inventory.')
    return ledger.getvalue(),layout
def fileset(args):
    if len(args)==1:
        d=Path(args[0])
        return (d/'manuscript.pdf').read_bytes(),{p.relative_to(d).as_posix():p.read_bytes() for p in [d/'manuscript.tex',d/'manuscript.bbl',*d.glob('figures/*.pdf')]}
    with tarfile.open(args[1],'r:gz') as f:
        return Path(args[0]).read_bytes(),{m.name:f.extractfile(m).read() for m in f if m.isfile()}


def quantities(layout):
    from flint import arb,ctx
    ctx.prec=256
    fields=dict(line.split('\t') for line in Path('block/intervals.tsv').read_text().splitlines())
    first=Path('records/platform1.txt').read_text().split('GROUP 40\n')[1].split('END release 256')[0]
    refined=dict(line.split('\t') for line in first.splitlines() if '\t' in line)
    tests={}
    def add(s,why):
        assert s.lstrip('+-') in terms(layout),s
        tests[s.lstrip('+-')]=why
    def close(x,s,why):
        if isinstance(x,str): a,b=verify.ball(x)
        else:a=b=x
        tol=Q(1,2*10**len(s.split('.')[1]))
        assert Q(s)-tol<=a<=b<=Q(s)+tol,(a,b,s)
        add(s,why)
    def outward(x,y,a,b,why):
        lo=verify.ball(x)[0]
        hi=verify.ball(y)[1]
        assert Q(a)<lo<hi<Q(b),(why,lo,hi,a,b)
        add(a,why)
        add(b,why)
    for line in Path('records/cutoff.txt').read_text().splitlines():
        bits=line.split()
        if bits[0]=='capacity' and bits[1]!='1' or bits[0]=='separation':
            for n in bits[2:4]:
                v=int(n)
                add(f'{v//10**12}.{v%10**12:012d}',bits[0]+' q='+bits[1])
    for n,lim,strip in [(2,'0.824281755',[('0.80198','0.84229'),('0.82028','0.82777'),('0.82362','0.82488')]),
                        (3,'1.089057542',[('0.98099','1.19005'),('1.06822','1.10904'),('1.08552','1.09248')])]:
        name=f'SU{n}.strip.'
        close(fields[name+'limit'],lim,name+'limit')
        for m,(a,b) in zip([32,256,2048],strip):
            k=name+str(m)
            outward(fields[k+'.lower'],fields[k+'.upper'],a,b,k)
    values=['2.083333 4.687500','0.154583 0.347813','-0.449099 -1.137834','-0.252713 -0.650391','-0.549137 -1.384234','-0.447783 -1.134839','-0.569825 -1.430945','-0.562496 -1.413906']
    for line,pair in zip(Path('block/exact.txt').read_text().splitlines(),values,strict=True):
        name,t,c,z,det,w,x,y=line.split()
        for v,s in zip([x,y],pair.split()):
            assert int(abs(Q(v))*10**6+Q(1,2))==abs(Q(s))*10**6
            close(Q(v),s,name)
    r=Q(14,5)
    gamma=(6*(Q(2**20)/Q(5773540071,42875))**4/(r**32-1))**2*sum(r**(2*j) for j in range(-14,15))
    assert Q('0.71266')<4000**2*gamma<Q('0.71268')
    for s in ['0.71266','0.71268']:add(s,'squared quadrature factor')
    for n,a,b,c,d,mean,rms,err in [
        (2,'-0.77504','-0.77353','-0.774288301','-0.774287903','-0.774288101771389','3.00354737136','1.98752'),
        (3,'-1.92633','-1.92255','-1.924440396','-1.924439395','-1.924439895652291','7.55881594592','5.00184')]:
        k=f'soft.SU{n}.'
        outward(fields[k+'lower'],fields[k+'upper'],a,b,'grid 32')
        outward(refined[k+'lower'],refined[k+'upper'],c,d,'grid 40')
        close(refined[k+'mean'],mean,'grid 40 mean')
        close(refined[k+'rms'],rms,'grid 40 RMS')
        assert verify.ball(refined[k+'rms'])[1]*(r**32-1)/(4000*(r**40-1))<Q(err)*Q(1,10**7)
        add(err,'grid 40 error mantissa')
    pi=arb.pi()
    add('0.152859325','Moore input')
    for n,s,t,u,v in [(2,'0.31669','0.31669129','0.07918','0.31672'),(3,'0.92089','0.92088873','0.10232','0.92088')]:
        step=n*(2*pi*(2*n*n-3)/(9*n)+n*(37*arb('0.152859325')/12-pi/9))/(4*pi)
        for val in (s,t):close(step.str(40),val,'pure gauge step')
        assert n*n*Q(u)==Q(v)
        add(v,'spacing cross-check')
    assert Q('0.119')*2==Q('0.238') and Q('0.0521383321')*2<Q('0.119')
    assert Q('0.035253100938')*2==Q('0.070506201876')
    for s in ['0.119','0.238','0.0521383321','0.035253100938','0.070506201876']:add(s,'external trace data or conditional arithmetic')
    for b,f,k,m in [('2.75','1.375','-0.77504','0.59996'),('4.3535','2.17675','-1.92633','0.25042')]:
        assert Q(b)/2==Q(f) and Q(k)+Q(f)==Q(m)
        for s in (b,f,m):add(s,'iteration data and floor')
    for n,a,b in [(1,'1.45857','1.45858'),(2,'-3.30501','-3.30500'),(4,'-1.24150','-1.24149'),(8,'-0.23145','-0.23144'),(16,'-0.05386','-0.05385'),(32,'-0.01327','-0.01326'),(64,'-0.00331','-0.00330')]:
        x=fields[f'SU3.delta.{n}']
        outward(x,x,a,b,'fixed-grid shape')
    assert verify.ball(fields['SU2.delta16.upper'])[1]<Q('-0.0011866')
    assert all(verify.ball(fields['err.'+n+'.'+k])[1]<Q('7.53e-11') for n in ['16','32'] for k in ['A','B'])
    assert verify.ball(fields['A.minimum'])[0]>Q('0.000766') and verify.ball(fields['B.minimum'])[0]>Q('0.0000999')
    assert 1+Q('0.002')==Q('1.002') and 1-Q('0.0001')==Q('0.9999') and Q('1.002')+Q('0.015')/2==Q('1.0095')
    for v in ['0.0011866','7.53','0.000766','0.0000999','0.002','0.0001','1.002','0.9999','0.015','1.0095']:add(v,'Bernstein comparison')
    for v in ['4.1','4.37.1','1011.1167','1712.10029','2111.12813','2201.03487','2608.10133','2612.03348']:add(v,'reference or version')
    assert {v for v in terms(layout) if '.' in v}==set(tests)
    print(len(tests),'distinct dotted numbers checked, including references and version')
    return tests
if __name__=='__main__':
    args=sys.argv[1:]
    emit='--record' in args
    if emit:args.remove('--record')
    pdf,files=fileset(args)
    ledger,layout=verify_text(pdf,files)
    tests=quantities(layout)
    dec=lambda x:Counter(re.findall(r'[+−-]?\d+\.\d+(?:\.\d+)*',re.sub(r'([+-]) +(?=\d+\.\d+)',r'\1',x.replace('−','-'))))
    body=files['manuscript.tex'].decode().split(r'\begin{document}')[1]
    # Allow interword glue before the positive interpolation coefficient.
    source=dec(body)
    output=dec(layout.split('[1] K. G. Wilson')[0])
    assert output==source,(source-output,output-source)
    for name,value in [('tokens.tsv',ledger),('decimals.json',json.dumps(tests,indent=2,sort_keys=True)+'\n')]:
        p=Path('records')/name
        if emit:p.write_text(value)
        assert p.read_text()==value
    print('All decimal signs and multiplicities agree. PASS')

