"""Reconcile Poppler raw text with the numerical ledger and computation records.
Run from the verification root with raw.txt and a rebuilt manuscript directory.
The ledger distinguishes measured quantities from indices, powers and cross-references.
"""
if not __debug__: raise SystemExit("Use normal Python")
import sys, re, csv, hashlib
from decimal import Decimal
from collections import Counter
from pathlib import Path
from flint import fmpq as Q, arb, ctx
ctx.prec=220
ctx.threads=1
raw=Path(sys.argv[1]).read_text()
art=Path(sys.argv[2])
tex=(art/'manuscript.tex').read_text()
aux=(art/'manuscript.aux').read_text()
rec=Path('receipts')
def read(p): return (rec/p).read_text()
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def tokens(s):return re.findall(r'\d+(?:\.\d+)*',s)
pages=raw.rstrip('\n\f').split('\f')
assert len(pages)==35
assert "January 1, 2027" in tex
assert 'January 1, 2027' in pages[0]
# One equation number per printed row, plus every named use.
roman='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI'.split()
counts=[0,13,10,13,16,5,12,10,8,15,6,7,10,16,1,0]
eq=Counter(f'{s}.{i+1}' for s,n in zip(roman,counts) for i in range(n))
labs=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
for label in re.findall(r'\\eqref\{([^}]+)\}',tex):
    assert labs[label] in eq
    eq[labs[label]]+=1
eqpat=r'\(([IVX]+\.\d+)\)'
assert Counter(re.findall(eqpat,raw))==eq
# Bibliography numbers, journal data and arXiv versions.
bib=dict((int(i),key) for key,i in re.findall(r'\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
assert set(bib)==set(range(1,26))
lit={r['key']:r for r in csv.DictReader(read('literature.tsv').splitlines(),delimiter='\t')}
def ref(i):
    key=bib[i]
    if key in ['orr','ht']:
        j=['26','1755','1985'] if key=='orr' else ['10','307','1993']
        assert all(x in read('journals.txt') for x in j)
        return [str(i)]+j
    r=lit[key]
    stamp=r['identifier']+r['version']+' ('+r['posting'][-4:]+')'
    assert 'arXiv:'+stamp in raw.replace('\n',' ')
    return [str(i)]+tokens(stamp)
# Derived checks use execution records rather than rounded table input.
linux=read('linux.log')
for name in ['linux.log','darwin.log']:
    log=read(name)
    assert log.endswith('PASS suite\n')
    assert [s for s in log.splitlines() if s.startswith(('operator sha256','prefix sha256','PASS suite'))]==read('expected.txt').splitlines()
    for path in Path('src').iterdir():
        if path.suffix in ('.py','.sh'):assert digest(path)+' '+path.name in log
    ranks=re.findall(r'constant contacts \w+ system \d+ x \d+ rank (\d+) => (\d+)',log)
    assert len(ranks)==24 and ranks==ranks[:6]*4
    ranks=[x for pair in ranks[:6] for x in pair]
    assert list(map(int,ranks))==[5,6,8,9,7,8,10,11,10,11,13,14]
    sizes=[]
    for a,b,c in zip(re.findall(r'Cubic action monomials (\d+)',log)[:4],
                     re.findall(r'Vacuum, first and second Schur rows \[(\d+),',log),
                     re.findall(r'Normal-form row sizes (.*)',log)):
        r=tokens(c)[:8]
        assert r[::2]==r[1::2]
        sizes.extend([a,b]+r[::2])
    if name=='linux.log':initial=sizes
    assert sizes==initial and len(sizes)==24
    blocks=log.split('symbol rows in order ')[1:]
    assert len(blocks)==4
    for block in blocks:
        rows={}
        for i,line in enumerate(block.splitlines()[1:17]):
            assert line.startswith(str(i)+' ')
            rows[i]=[int(x or 0) for x in re.findall(r'\{(?:\(-4, -6, 0, \(\), \(\)\): (-?\d+))?\}',line)]
        assert all(len(v)==3 for v in rows.values())
        assert {k:v for k,v in rows.items() if any(v)}=={3:[32,32,0],6:[2,1,1],9:[0,-1,1],13:[0,0,-72],14:[0,0,-72]}
        assert [x-y-z for x,y,z in rows.values()]==[0]*13+[72,72,0]
    assert 'plain minus tuned: -3/8 (box+4L) for both parities PASS' in log
    assert '(-24/5)*x^4 + (-24)*x^2 + 144' in log
    assert '(-1/12)*x^2 + (-1)' in log
assert read('variation.log').count('PASS first mixed metric response')==4
assert read('negative.log').count('exit=1')==15
assert read('negative.log').count('AssertionError')==5
assert read('negative.log').count('Verification requires assertions')==10
assert read('optimized.txt').count('exit=1 Verification requires assertions')==2
# Lean inventory is measured directly from the declarations and proof receipts.
cert=Path('lean/Certificate.lean').read_text()
sections=re.split(r'^section \w+$',cert,flags=re.M)[1:]
thms=[str(len(re.findall('^theorem ',s,re.M))) for s in sections]
assert thms=='21 24 13 18 6 21 14'.split()
assert sum(map(int,thms))==117
assert read('lean/baseline.log').count('[propext, Classical.choice, Quot.sound]')==116
assert "'Cert.inverse_p_recursion' depends on axioms: [propext, Quot.sound]" in read('lean/baseline.log')
assert read('lean/reject.log').count('REJECT ')==40
assert 'PASS 40 single edits to statements, unchanged proofs, 41 mapped errors' in read('lean/inspection.log')
assert 'version 4.37.1,' in read('lean/version.log')
# Arb bounds for every quoted transcendental decimal, including rounding.
def F(t):return t.cos()*t.cos().atanh()-1
roots=['33.5341648725','33.5341648726']
assert F(arb(Q(335341648725,10**10))*arb.pi()/180)>0
assert F(arb(Q(335341648726,10**10))*arb.pi()/180)<0
assert all(x in read('symbolic.log') for x in roots)
critical=[]
for theta,mant,ex in [('0.01','2.98480261',10),('0.1','1.37725586',6),('0.4','8.59149530',5)]:
    t=arb(Q(str(Decimal(theta).as_integer_ratio()[0])+'/'+str(Decimal(theta).as_integer_ratio()[1])))
    c=t.cos()
    value=F(t)*t.sin()**4/(24+120*c*c)
    assert abs(value*10**(ex+8)-int(mant.replace('.','')))<arb(1)/2
    assert f'{theta} {mant} ×10−{ex}' in raw
    critical.extend([theta,mant,'10',str(ex)])
# Coefficient and illustrative-value cross-checks.
assert 24*(1+5)==144==3*8*6 and 24*5==120 and 4*144//6==96
assert (3*Q(1,3)-1)**2==0 and (3*Q(1,5)-1)**2==4*Q(1,5)**2
assert 4*5==20 and 5*6==30 and 21-30==-9 and 2*20+1==41
assert Q(3,4)<=1 and Q(1,2)<=1 and Q(3,4)>1-Q(1,2)
assert 2*6**2==72 and 72//8==9 and 16*Q(9,8)==18==72*Q(1,2)**2
assert 2*Q(8,36)==Q(4,9)
assert Q(2,10**5)*10000==Q(1,5)
assert art.joinpath('points.tex').read_bytes()==Path(sys.argv[3]).read_bytes()
N=1024
assert 3*N*4==12288 and 'PASS 12288' in read('residues.log')
assert 'through 1024 and two polynomial residue checks for each k through 64' in linux
tails=[]
floors=[int(v) for v in re.findall(r'in \[ (\d+) ,',read('residues.log'))]
for k in range(3):
    assert 2**k-1-k==k*(k-1)//2
    tails.extend(map(str,[k,*floors[2*k:2*k+2]]))
assert len(tails)==9
assert '−72|g|' in raw and '32 1 −1 0' in raw
assert '2 ×10−5' in raw
# The reviewed page ledger records individual glyph groups. Parentheses keep
# a multi-digit run together. Powers adjacent in raw extraction include
# 10^4 -> 104, 10^0 -> 100, 10^15 -> 1015. Signs are separate math glyphs.
fields={'@ranks':ranks,'@sizes':sizes,'@critical':critical,'@tails':tails,'@counts':thms,
        '@bib1':sum((ref(i) for i in range(1,6)),[]),'@bib2':sum((ref(i) for i in range(6,26)),[])}
ledger={}
for line in Path('extra/values.txt').read_text().splitlines():
    p,context,*groups=line.split()
    values=[]
    for group in groups:
        if group.startswith('@'):values.extend(fields[group])
        else: values.extend(a or b for a,b in re.findall(r'\(([\d.]+)\)|(\d)',group))
    ledger[int(p)]=(context,values)
assert len(ledger)==len(pages)
total=0
print('page\tline\ttoken\tbasis')
for i,page in enumerate(pages,1):
    context,expected=ledger[i]
    eqspans=[m.span() for m in re.finditer(eqpat,page)]
    cursor=0
    for j,m in enumerate(re.finditer(r'\d+(?:\.\d+)*',page)):
        x=m.group()
        if j==0 and i>1:
            basis='pagination'
            assert x==str(i)
        elif any(a<=m.start()<b for a,b in eqspans):basis='equation or reference'
        else:
            assert cursor<len(expected) and x==expected[cursor],(i,cursor,x,expected[cursor:cursor+8])
            basis=context
            cursor+=1
        print(i,page[:m.start()].count('\n')+1,x,basis,sep='\t')
        total+=1
    assert cursor==len(expected),(i,cursor,len(expected))
assert total==len(tokens(raw))
print('PASS',total,'tokens on',len(pages),'pages including',sum(eq.values()),'equation labels and calls',file=sys.stderr)
