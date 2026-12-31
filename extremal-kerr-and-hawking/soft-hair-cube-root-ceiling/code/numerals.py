"""Reconcile each pdftotext -raw number with the TeX glyph stream in page order.
With --trace use freshly traced logs of the manuscript and all three figures.
With --write also emit the token ledger. Otherwise check the distributed ledger.
"""
from pathlib import Path
import collections,hashlib,re,subprocess,argparse
from decimal import Decimal as D,getcontext
getcontext().prec=130
if not __debug__:raise SystemExit('Enable assertions')
base=Path(__file__).resolve().parent
ev=base/'evidence'
def extract(p):
    return subprocess.check_output(['pdftotext','-raw',str(p),'-'],text=True)
def digits(s):return ''.join(re.findall(r'\d',s))
def check_traces(trace,raw,pdf):
    def blocks(name):
        s=(trace/(name+'.log')).read_text(errors='replace')
        return re.split(r'Completed box being shipped out \[\d+\]',s)[1:]
    def stream(block,figs=None):
        for line in block.splitlines():
            m=re.match(r'^[.]+\\(?:T1|OT1)/[^ ]+ (?:\([+-]?\d+\) )?(\d)$',line)
            if m:yield m[1]
            if r'\pdfrefximage(' in line:
                fig=next(figs)
                block,=blocks(fig)
                data=''.join(stream(block))
                assert data==digits(extract(trace/(fig+'.pdf'))),fig
                yield data
    assert (trace/'manuscript.pdf').read_bytes()==pdf.read_bytes()
    pages=blocks('manuscript')
    assert len(pages)==len(raw)==31
    figures=iter(['saving','lattice','news'])
    for n,(block,text) in enumerate(zip(pages,raw),1):
        assert ''.join(stream(block,figures))==digits(text),n
    assert next(figures,None) is None
def balls(log,prefix,index=0):
    data=(ev/(log+'.log')).read_text().splitlines()
    line=[l for l in data if l.startswith(prefix)][index]
    return [(D(m)-D(r),D(m)+D(r)) for m,r in re.findall(r'\[([-+.\de]+) \+/- ([-+.\de]+)\]',line)]
def checked_claims():
    checked={}
    def test(token,ball,method='prefix',power=0):
        val=D(token.replace(',',''))
        l,h=[D(10)**power*x for x in ball]
        unit=D(10)**val.as_tuple().exponent
        if method=='prefix':assert val<=l<=h<val+unit,(token,l,h)
        elif method=='rounded':assert val-unit/2<l<=h<val+unit/2,(token,l,h)
        elif method=='lower':assert l>val,(token,l)
        elif method=='upper':assert h<val,(token,h)
        else:raise ValueError(method)
        checked[token]=method
    U=balls('scalars','baseline ')[1]
    test('110.329516801785',U)
    rate=balls('hermitian','M ')[-1]
    for k in ['1.53795419343387856','1.537954193433878563699']:test(k,rate)
    for k in ['1.53795','1.53795418']:test(k,balls('hermitian','finite score')[0],'lower')
    test('0.1769206934255553',balls('hermitian','disk 7 1 111')[0])
    for k,b in zip(['24.536418293148032','3.613036776884014','1.540564925348320'],balls('hermitian','M ')):test(k,b)
    for i,(tag,r,e,total,cu,top) in enumerate([
        ('coupled','2.673769942324','2.608309993169','4.654608990778','2.67376995','4.65461'),
        ('poisson','2.231594820822','3.289459656238','5.521054488061','2.23159483','5.52106')]):
        rb,tb=balls('quadrature','record ',i)
        test(r,rb,'rounded')
        test(cu,rb,'upper')
        test(e,balls('quadrature',tag+' bins')[0],'rounded')
        test(total,tb,'rounded')
        test(top,tb,'upper')
        if not i:
            test('4.654608990777835',tb)
            test('4.654609',tb,'upper')
    a,b=balls('quadrature','price ')
    test('3.483868861174759',a)
    test('0.627470964715',b,'rounded')
    test('3.0691312186',balls('quadrature','REJECT 3.070 at')[0])
    test('3.070',balls('quadrature','REJECT 3.070 at')[0],'upper')
    test('3.8',balls('quadrature','tree nodes')[0],'lower',11)
    assert 'tree nodes leaves depth 85393 42698 24' in (ev/'quadrature.log').read_text()
    assert 94*2048==192512 and 11*32==352
    for token in ['85,393','42,698','192,512','352']:checked[token]='count'
    hi,lo,ratio,unif=balls('scalars','high low')
    test('1.000000283',hi,'upper')
    test('1.756',lo,'upper',7)
    for k in ['1.00000039701900996','1.0000003970190099624']:test(k,ratio)
    for b in [ratio,unif]:test('1.00000040',b,'upper')
    test('0.397019',tuple(x-1 for x in ratio),'rounded',6)
    test('2.24430',balls('scalars','tail slope')[1],'upper',50)
    test('6.22625',balls('rebuild','F_lower_endpoint ',2)[0],'lower',-29)
    c,e,v,_,price=balls('scalars','4.65461 bracket')
    test('3.03',c,'rounded')
    test('3.02650281218',c)
    test('1.88438',e,'upper',-30)
    test('0.00991631',v,'lower')
    test('0.00991631023478490066',v)
    test('1.23224',price,'upper')
    test('0.40662',balls('scalars','Scaled slope')[0],'lower')
    a,b=balls('scalars','chords ')
    test('0.66624',a,'lower')
    test('0.66709',b,'upper')
    test('2.23516',balls('scalars','5.52106 bracket')[1],'upper',-30)
    test('0.00594199934295628',balls('scalars','5.52106 bracket')[2])
    test('1.6688507794',balls('scalars','factor Poisson corrected')[0])
    test('13,317.578144',balls('scalars','factor baseline exact')[0])
    test('13,317.58',balls('scalars','factor baseline exact')[0],'rounded')
    test('1.4899',balls('scalars','centered T/tau 10 ')[0],'lower')
    a,b=balls('scalars','one uniform')
    test('1.63684',a,'lower')
    test('1.53841',b,'upper')
    return checked
def ledger(pages):
    pattern=r'\d+(?:,\d{3})*(?:\.\d+)?'
    claims=checked_claims()
    observed=set()
    out=['page\tline\ttoken_index\tdigit_offset\ttoken\tcheck']
    counts=collections.Counter()
    for page,text in enumerate(pages,1):
        offset=0
        for line,content in enumerate(text.splitlines(),1):
            for ix,token in enumerate(re.findall(pattern,content),1):
                observed.add(token)
                tag='glyph'
                if token in claims:tag+='+'+claims[token]
                counts[tag]+=1
                out.append(f'{page}\t{line}\t{ix}\t{offset}\t{token}\t{tag}')
                offset+=len(digits(token))
        assert offset==len(digits(text))
    assert set(claims)<=observed,set(claims)-observed
    print(len(out)-1,'tokens,',len(observed),'distinct,',sum(len(digits(x)) for x in pages),'digits,',len(claims),'tested numerical strings')
    print(dict(counts))
    return '\n'.join(out)+'\n'
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('pdf',type=Path)
    ap.add_argument('--trace',type=Path)
    ap.add_argument('--write',action='store_true')
    a=ap.parse_args()
    pages=extract(a.pdf).strip('\f').split('\f')
    print('sha256',hashlib.sha256(a.pdf.read_bytes()).hexdigest())
    if a.trace:
        check_traces(a.trace,pages,a.pdf)
        print('TeX shipout and extracted digits agree on all pages and all three figures')
    s=ledger(pages)
    path=ev/'numerals.tsv'
    if a.write:
        assert a.trace
        path.write_text(s)
    else:assert path.read_text()==s
    print('PASS')
