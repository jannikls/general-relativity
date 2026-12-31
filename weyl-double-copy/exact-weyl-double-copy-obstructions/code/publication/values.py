"""Check the printed numerical witnesses against the independent and interval runs."""
from pathlib import Path
from decimal import Decimal
from fractions import Fraction
import re, json, hashlib, csv, sys
import sympy
if not __debug__:
    raise SystemExit("Enable assertions")
print('Python',sys.version.split()[0], 'SymPy',sympy.__version__)
def log(s):
    return Path('logs',s+'.txt').read_text()
def digest(s):
    return hashlib.sha256(Path(s).read_bytes()).hexdigest()
idx=json.loads(Path('publication/numbers.json').read_text())
assert digest('manuscript.pdf')==idx['pdf_sha256']
rows=list(csv.DictReader(Path('publication/numbers.tsv').read_text().splitlines(),delimiter='\t'))
tokens=[x['token'] for x in rows]
assert len(tokens)==idx['tokens']
source=Path('manuscript.tex').read_text()
ext=log('extended')
replay=log('replay')
for job in ('geometry','collision','cartan','spin','classA','extra','waves'):
    assert (job+' reproduced '+digest('logs/'+job+'.txt')) in replay
assert 'determinant input restored' in replay
formal=log('lean')
assert digest('lean/Weyl.lean') in formal and '4.37.1' in formal
decls=re.findall(r'^theorem (\w+)',Path('lean/Weyl.lean').read_text(),re.M)
assert len(set(decls))==len(decls)==50
assert decls==re.findall(r"^'ExactCopy\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",formal,re.M)
mut=formal.split('\nMutant ')
assert len(mut)==11 and not re.search('error:|warning:|sorryAx',mut[0])
for i,block in enumerate(mut[1:],1):
    number,name=block.split()[:2]
    error=re.search(r'^Bad(\d+)\.lean:(\d+):\d+: error:',block,re.M)
    assert int(number)==int(error[1])==i and block.count('REJECTED')==1
    lines=Path('lean/Weyl.lean').read_text().splitlines()[:int(error[2])]
    assert [l.split()[1] for l in lines if l.startswith('theorem ')][-1]==name
assert ext.count('REJECTED')==9 and 'Both negative controls passed' in ext
print('Seven replay digests, 50 named declarations, 10 mutations and additional symbolic controls agree')
det=re.search(r'^z=3 (\d+)$',ext,re.M)[1]
assert det in tokens and 'degrees [(6, 28), (10, 36)]' in ext and '[(6, 28), (10, 36)]' in log('classA')
for z,sign in ((2,1),(3,-1)):
    value=re.search(r'N1 zero z= '+str(z)+r' det (-?\d+)',ext)[1]
    assert int(value)*sign>0
    assert ('$%d$ & $6$ & $10$ & $%s$'%(z,'+' if sign==1 else '-')) in source
    if z==3:
        assert value in log('classA')
for key,lf in [('9437184','extra'),('2359296','waves')]:
    assert key in tokens and key in log(lf)
assert '((6,), 9437184)' in ext
print('Class A determinants, degree pairs, signs and separated normalizations agree')
curves=Path('figures/collision-body.tex').read_text()
kp=ext.split('== kp ==')[1].split('== wave ==')[0]
pairs=re.findall(r'^0[12] .+? (-?\d+\.\d+)$',kp,re.M)
assert len(pairs)==12
for group in [0,6]:
    for k,j in [(0,3),(1,2),(4,5)]:
        a,b=[Decimal(pairs[group+i]) for i in [k,j]]
        assert a==-b and a
        value=format(abs(a),'.10f')
        assert value in tokens and value.lstrip('0') in curves
assert '3/4 -422/105 2/7' in kp and '8/15 -1101/85 11/5' in kp
for number in ('9194834113','41371','1971716706432','888828905000092469','277814375483014217','257637649640448'):
    assert number in tokens and number in log('collision')
print('Both collision points, all 12 nonzero signed components, 6 rounded pairs and radical coefficients agree')
waves=Path('figures/waves-body.tex').read_text()
jets=re.findall(r'^jet \d exact (\S+) (\S+) decimals',ext,re.M)
assert len(jets)==3
for pair in jets:
    for s in pair:
        val=Fraction(s)
        assert format(Decimal(val.numerator)/Decimal(val.denominator),'.9f') in waves
assert '288 exact nonzero jets' in ext and 'angular eigenvalues and leading powers 157' in ext
assert 'Kasner exact rational axis cases 3063' in ext
for t in ('288','157','3063','1728','96','50'):
    assert t in tokens
print('All six first-jet plot coordinates and counts agree')
blocks=[]
for machine in ('arm64','x86-a','x86-b'):
    txt=log(machine)
    for f in ('balls.cpp','coeffs.h'):
        assert digest('src/'+f) in txt
    blocks.append(txt[txt.index('precision 256'):txt.index('PASS')])
    for prec,acc in [(256,218),(512,474)]:
        portion=txt.split('precision '+str(prec)+' bits')[1].split('precision ')[0]
        assert 'zero enclosures 6772 exclusions 9942 min relative accuracy of exclusions '+str(acc)+' bits' in portion
        assert '%d & 6772 & 9942 & %d'%(prec,acc) in source
        assert '1728 leading harmonic tests' in portion and 'cases 3063' in portion
    assert 'scratch removed and checked' in txt
assert len(set(blocks))==1
print('Three identical precision blocks',hashlib.sha256(blocks[0].encode()).hexdigest())
print('PASS')
