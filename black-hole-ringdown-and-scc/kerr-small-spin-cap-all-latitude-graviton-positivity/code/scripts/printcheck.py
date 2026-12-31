"""Verify the numeric transcript of the accompanying PDF and its data tables.

Input is UTF-8 output of pdftotext -raw. Run from the archive root.
"""
import csv,math,re,sys
from decimal import Decimal as D
from pathlib import Path
if not __debug__: raise SystemExit('Verification requires assertions.')
def read(path):return Path(path).read_text(encoding="utf-8")
def numbers(s):
    # Preserve the commas in the index list and the three ellipse parameters.
    for n in ('50,000,000','11,980,800','5,397,158','5,400,000','604,800','426,918',
              '214,255','32,768','78,000','77,000','76,261','11,616','4,096','9,224','8,887','2,989','1,300'):
        s=s.replace(n,n.replace(',',''))
    return re.findall(r'[0-9]+(?:\.[0-9]+)*|\.[0-9]+',s)
def transcript(raw):
    for p,page in enumerate(raw.strip().split('\f'),1):
        for i,line in enumerate(page.splitlines(),1):
            for t in numbers(line):yield p,i,t,line
def balls(s):
    return [(D(v)-D(e),D(v)+D(e)) for v,e in re.findall(r'\[([-+0-9.e]+) \+/- ([-+0-9.e]+)\]',s)]
def verify(raw):
    rows=list(csv.DictReader(open('data/rows.csv')))
    printed=re.findall(r'\b([DFM]) (\d+) (\d+) (\d{8,10})\b',raw)
    assert len(printed)==len(rows)==84
    expected=[];limits={};gap=0;least=10**14
    for row in rows:
        k=row['chart'];x,y=int(row['lo1000']),int(row['hi1000'])
        f,c,w=(int(row[a]) for a in ('lean_bound10','charge10','weighted_net10'))
        assert c=={'direct':700000,'mid':12500000,'far':20000000}[k]
        values=[int(v) for key,v in row.items() if key.endswith('_14')]
        assert len(values)==6 and min(values)>=10000*f and f>c
        assert f==values[0]//10**8*10000
        gap=max(gap,max(values)-min(values));least=min(least,min(values)-10000*f)
        v=(f-c)**2*(10**6+x*x)**3 if k=='direct' else (f-c)**2*10**18
        assert w*w*10**18<=v<(w+1)**2*10**18
        limits[k]=min(w,limits.get(k,w))
        expected.append((k[0].upper(),str(x),str(y),str(w)))
    assert printed==[expected[j+i] for i in range(28) for j in (0,28,56)]
    assert (gap,least)==(3350,1197010) and all(str(i) in raw for i in (gap,least))
    assert limits=={'direct':113270000,'mid':86770000,'far':331640000}
    print('84 printed rows, 504 comparisons and both integer square bounds passed')
    nets=[]
    for system in ('alphaBox','betaBox','gammaBox'):
        t=[]
        for bits in (256,512):
            out=read(f'logs/{system}/out/{bits}.outer')
            values=list(map(int,re.search(r'^net14 (.*)$',out,re.M)[1].split()))
            g,*charges,z=values
            n=g-sum(charges)
            assert len(charges)==4 and 0<=z-n<=5 and n>=560000000000
            t.append(values+[n]);nets.append(n)
        for tag,(x,y) in zip(['G','L1','L2','L3','L4','Z','G − L'],zip(*t)):
            assert f'{tag} {x} {y}' in raw.splitlines()
    assert D(min(nets))/10**14==D('0.00562923009089')
    assert D('.0056')-D('.000003')==D('.005597')==D('.0039')+D('.001697')
    assert D('1e-8')/D('2e-16')==50000000
    assert D('3.55998')*D('.53')**2<1<D('3.6')*D('.53')**2
    assert D('3.56')*70225-1==D(10000)*(70225//2809)
    assert all(t in raw for t in ['0.00562923009089','0.005597','0.001697','0.0039','50,000,000','3.55998','70225'])
    checks=re.findall('region ([012]) left ([0-9]+) right ([0-9]+) net12 ([0-9]+)',read('logs/checks/enclosed.log'))
    assert len(checks)==84
    assert {(int(k),int(x),int(y)) for k,x,y,z in checks}=={('DMF'.index(k),int(x),int(y)) for k,x,y,_ in expected}
    alt=[min(int(z) for k,x,y,z in checks if int(k)==i)//10**6 for i in range(3)]
    p=read('logs/checks/polar.log').split('alternate outer before common')[1]
    alt.append(int((balls(p)[0][0]-D('0.000003'))*10**6))
    assert alt==[13883,29185,40809,8924]
    for i,(tag,c,w) in enumerate([('52 rows',70,11327),('22 rows',1250,8677),('10 rows',2000,33164),('6 ledgers',3,5597)]):
        assert f'{tag} 0.{c:06d} 0.{w:06d} 0.{alt[i]:06d}' in raw
        assert raw.count(f'0.{w:06d}')>=2 and raw.count(f'0.{alt[i]:06d}')>=2
    print('Six outer subtractions, four regional floors and four separate minima passed')
    base=read('src2/budget.hpp')
    def cap(key):return re.search(key+r'\[20\]=\{([0-9,]+)\}',base)[1].split(',')
    tab=[s.split('|') for s in read('RADIAL.md').splitlines() if s.startswith('| ')][1:]
    assert len(tab)==20
    for i,(s,k,l) in enumerate(zip(tab,cap('ck'),cap('ci'))):
        j=str(i-6).replace('-','−')
        assert f'{j} {s[3].strip()} {k} {l}' in raw.splitlines()
    for x in [210*48*60,208*144*400,132*88,800+500,16*20,52+22+10]:
        assert str(x) in raw
    print('20 printed pairs of radial ceilings, small-momentum upper bounds and grid counts passed')
    for line in read('logs/checks/analysis.log').splitlines():
        if 'series bits' not in line:continue
        ranges=balls(line)
        assert len(ranges)==5
        for (lo,hi),ln,power in zip(ranges,raw.split('Lower Upper\n')[1].splitlines()[:5],[0,0,8,0,0]):
            left,right=map(D,ln.split()[-2:])
            assert left<=lo*10**power<=hi*10**power<=right
        assert D('1.000510389157')<ranges[-1][0]<=ranges[-1][1]<D('1.000510389158')
    assert raw.count('1.000510389157')>=4
    a=balls(next(s for s in read('logs/alphaBox/out/256.finite_angular').splitlines() if s.startswith('angular 800 ')))
    for i,edge in [(0,'-6.002947'),(1,'-5.997056'),(3,'-2.004072'),(4,'-1.995925'),(5,'.479999')]:
        assert (D(edge)<=a[i][0] if i in (0,3,5) else D(edge)>=a[i][1])
        assert edge.lstrip('-') in raw
    for x,v in [(4,17930),(10,1663952)]:
        assert (15+4*x+2*x*x)*(4+x+5*x*x+x**3+x**4//2)+2+8*x+8*x*x+2*x**3==v
        assert f'{D(v)/1000000:.6f}'.lstrip('0') in raw
    print('Witness intervals at both precisions, finite slab example and polynomial endpoints passed')
    records=read('logs/checks/validation.log')
    for section in re.split(r'^bits (?:256|512)$',records,flags=re.M)[1:]:
        def top(label):return balls(next(s for s in section.splitlines() if s.startswith(label+' ')))[0][1]
        for tag,ceiling in zip('D1 D2 D3 D4 T1 T2 T3 T4 T5 strip low low2'.split(),
          '2.389922e-5 3.609105e-5 4.593871e-11 1.766280e-7 3.732940e-7 1.631027e-6 1.227569e-9 1.944370e-10 .001171381 .000655646 .000000861 .000000506'.split()):
            assert top(tag)<D(ceiling) and ceiling.replace('e-',' ×10−') in raw
        for tag,ceiling in zip('common direct mid far'.split(),'.000001466 .000063167 .001176387 .001832032'.split()):
            line=next(s for s in section.splitlines() if s.startswith(tag+' ') and ' < ' in s)
            assert balls(line)[0][1]<D(ceiling) and ceiling in raw
    print('Printed component prices and revised exterior totals passed')
if __name__=='__main__':
    raw=read(sys.argv[1])
    verify(raw)
    actual=[(str(p),str(i),t) for p,i,t,_ in transcript(raw)]
    expected=[(r['page'],r['line'],r['token']) for r in csv.DictReader(open('data/numeric.csv'))]
    assert actual==expected
    print('PASS printed numeric transcript',len(actual),'of',len(expected))
