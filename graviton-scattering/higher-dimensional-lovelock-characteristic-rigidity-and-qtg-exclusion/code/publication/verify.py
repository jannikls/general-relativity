"""Reconcile printed decimal strings with certificates and a keyed equation ledger."""
if not __debug__:
    raise RuntimeError("Certification requires assertions.")
from pathlib import Path
import sys, hashlib, re, math, ast
from collections import Counter
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'code'))
import exact as X
def content(f):return (base/f).read_text()
def log(f,group='alpha'):return content('evidence/'+group+'/'+f+'.log')
def nums(s):return re.findall('[0-9]+',s)
def integers(s):return list(map(int,nums(s)))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
raw,src,pdf=map(Path,sys.argv[1:4])
text=raw.read_text()
tex=(src/'manuscript.tex').read_text()
assert sha(pdf)=='1af2fb986c57f627b2aafe6eabf0c515b797782f449bdcb41df2300c67320b9e'
pages=text.rstrip('\n\f').split('\f')
assert len(pages)==37 and '??' not in text
for f in ('rebuild','space','negative','flags','profiles','run','jacobi','geometric','direct','span','transfer'):
    assert log(f)==log(f,'beta')
for f in ('flint','whole'):
    assert log(f).splitlines()[:-1]==log(f,'beta').splitlines()[:-1]
for group in ('alpha','beta'):
    assert 'PASS complete numerical replay' in log('verify',group)
    assert 'PASS 21/21' in log('negative',group)
    assert 'PASS invalid inputs' in log('negative',group)
    assert log('verify',group).count('REJECT NDEBUG')==3
db=X.json.loads((base/'evidence/pencils.json').read_text())
assert len(db)==45
positions=coeffs=0
def row(D,tag):
    a=db[str(D)+'_'+tag]
    n=D*(D-1)//2
    k=a['step']
    r=list(map(X.Q,a['ratio']))
    degree=len(r)-1
    N=2*n-2*D+k*degree
    return k,degree,N
for name,a in db.items():
    D=int(name[0]); n=D*(D-1)//2
    k,degree,N=row(D,name[2:])
    assert a['ratio']==list(map(str,X.pencil(a['A'],a['B'])))
    assert f'{name} charpoly OK n={n} degree={degree} data={N}\n' in log('flint')
    assert f'{name} Z[t] deg={degree} OK\n' in log('whole')
    positions+=n+1;coeffs+=degree+1
assert positions==675 and coeffs==347
assert f'{coeffs} supplied coefficients' in log('transfer')
groups={}
def reg(label,*seq):
    assert label not in groups
    groups[label]=list(map(str,seq))
D3=range(5,8)
for tag in ('GR','EH_X6','Z_one','one_rest','rank_two','two_rest','two_tilt'):
    k,deg,data=zip(*(row(D,tag) for D in D3))
    assert len(set(k))==1
    reg(tag,k[0],*deg,*data)
    reg(tag+'counts',*data)
    reg(tag+'degrees',*deg)
for D in D3:
    assert row(D,'GR')==row(D,'EGB')==row(D,'EGB_X6')==row(D,'EH_X6')
    n=D*(D-1)//2
    assert row(D,'Z_one')[1]==n-1 and row(D,'two_tilt')[1]==2*(n//2)
    assert row(D,'one_rest')[1]==2*(D-2) and row(D,'rank_two')[1]==4
    assert X.Z(D)==[0,8*(2*D-3)*(D-4),24*D,9*D-24,-24*(D-2),48*(D-2),-12*(3*D-4),3*D]
    figure=[D]+[row(D,key)[2] for key in ('GR','one_rest','two_tilt','Z_one')]
    assert '/'.join(map(str,figure)) in tex
assert X.X6==[4,-8,24,3,-24,16,-12,1]
assert X.T1==[2,0,0,3,-12,0,0,0] and X.T2==[0,8,-24,3,0,0,0,0]
assert [2*x-y for x,y in zip(X.T1,X.T2)][:5]==X.X6[:5]
reg('Euler',*map(abs,X.X6))
assert '0,8b,24D,9D-24,-24(D-2),48(D-2)' in tex
reg('Zrow',2,3,4,8,0,8,24,9,24,24,2,48,2,12,3,4,3)
reg('tuned',1,1,6,3,2,2,2,3,3,8)
reg('dims',*D3)
reg('dimensions',*range(4,8))
reg('axis',*range(0,71,10))
reg('schedule',*range(1,7),3,4,5)
for m in (3,4,5):
    r=m-2
    assert f'/{r}/{2*r}' in tex and all(j<=5 for j in range(r+1,2*r))
assert 2*(4-1)>4 and 2*2+2+2==8
for D,weights in ((5,[1,-1]),(6,[1,1,-4])):
    assert sum(weights[min(j,D-j)-1] for j in range(1,D))==0
    assert all(weights)
spans=[];T=B=0;grams=[]
for D in range(4,8):
    d=D-2
    R=D**2*(D**2-1)//12
    a,b=map(int,re.search(rf'^{D} pair basis {R} .*full/Weyl (\d+) (\d+)$',log('space'),re.M).groups())
    u=math.comb(d+2,3)-d; v=d*(d+1)//2-1
    assert f'{D} independent transverse {u} longitudinal {v} OK' in log('space')
    assert f'D{D}: {R} independent Riemanns.' in log('span')
    spans += [D,R,a,b,u,v]; T+=u;B+=v
    G=X.gram(d,X.profile(d,0))
    grams.append(X.det(G))
    assert f'D{D} detQ={grams[-1]}' in log('run')
    V=X.gram(d,next(X.harmonic(d)))
    assert V==X.mat(d,lambda i,j:2*int(i==j<2))
    for tag in ('one_rest','one_tilt'):
        p=db[f'{D}_{tag}']
        w=1 if tag=='one_rest' else 3+int(D==4)
        scale=X.Q(w**4,1 if tag=='one_rest' else 7)
        assert X.Q(p['ratio'][2])==288*scale*sum(G[i][i] for i in range(d))
reg('span',*spans);reg('basis',T,B);reg('Gram',*grams)
assert log('rebuild').count('inferred constant 288')==8
reg('Schur',24**2//2)
reg('unit',24**2)
reg('second',24**2//8)
assert 3*math.factorial(7-3)==72
assert 'cubic constant factor 72 anisotropic rank 21' in log('rebuild')
reg('Xcontrol',72,2,4,9,3,21,'106','103',4,6)
C=db['5_Z_one']['B'];ix=[0,4,7,9]
M=[[C[i][j] for j in ix] for i in ix]
factor=96*(5-2)
ms=X.exactdiv(M,factor)
assert ms==[[0,3,-2,-1],[3,0,-1,-2],[-2,-1,0,3],[-1,-2,3,0]]
reg('diagonal',factor,*[abs(x) for r in ms for x in r])
det=X.det([r[:-1] for r in M[:-1]])
assert f'minor {det} off product' in log('profiles')
reg('cofactor',det)
rest,tilt=(row(5,'Z_equal_'+s) for s in ('rest','tilt'))
reg('equal',rest[1],tilt[1],rest[2],tilt[2])
v=ast.literal_eval(re.search(r'primitive (\[.*?\]) metric',log('rebuild'))[1])
norm=sum(x**2 for x in v)-2*v[0]**2
assert norm==3719 and math.gcd(*v)==1
assert 'v=('+','.join(map(str,v)).replace('-','−')+'),' in text.replace(' ','')
reg('vector',*map(abs,v),2,norm)
test=[]
for tag in ('vvG','U_G'):
    for orient in ('rest','tilt'):
        name='5_'+tag+'_'+orient
        assert X.rank(db[name]['B'])==1
        test+=list(map(int,db[name]['ratio']))
    assert row(5,tag+'_rest')==row(5,tag+'_tilt')
    test.append(row(5,tag+'_rest')[2])
reg('squares',*test)
jac=[]
for D in (5,6):
    ranks=list(map(int,re.findall(rf'D {D} plane .*? rank (\d+)',log('jacobi'))))
    minors=[]
    for rr,nd,num in re.findall(rf'D {D} ranks (\[.*?\]) first 3 span {D} pivot-ordered minor digits (\d+) signed (-?\d+)',log('geometric')):
        assert ranks==ast.literal_eval(rr) and int(nd)==len(num.lstrip('-'))
        minors.append(int(num))
    assert len(minors)==2 and ranks[-1]==D**2*(D**2-1)//12
    signed=[('+' if x>0 else '−')+str(len(str(abs(x))))+' digits' for x in minors]
    assert ' '.join(signed) in text
    jac += [D]+ranks+[len(str(abs(x))) for x in minors]
reg('Jacobi',*jac)
flag=[]
for m in (4,5):
    o,g,f,a,b=map(int,re.search(rf'm {m} orbits (\d+) monomials (\d+) free, meeting, combined (\d+) (\d+) (\d+)',log('geometric')).groups())
    assert f'm {m} orbits {o} rank free / A / A+B {f} {a} {b}' in log('flags')
    assert f==b
    flag+=[m,g,o,f,a,b,o-f]
reg('flags',*flag)
assert all(sum(c*t**s for c,t in zip((1,-8,8,-1),(-2,-1,1,2)))==12*(s==1) for s in range(5))
dense=[int(x) for x in re.findall(r'agree, (\d+) entries each',log('direct'))]
assert len(dense)==14 and sum(dense)==3136
assert max(sum(map(abs,X.Z(D))) for D in D3)<1300
assert 4*1300*7**6*128**3<10**17
reg('dense',len(dense),sum(dense),128,'76',1300,4,1300,'76','1283','1017')
reg('number',len(db))
reg('positions',positions,len(db),len(dense))
parts=['CoreProof','AuditProof','Bridge','Rays']
names=[re.findall(r'^theorem (\S+)',content('lean/'+f+'.lean'),re.M) for f in parts]
counts=list(map(len,names))
flat=sum(names,[])
assert len(set(flat))==len(flat)==148
assert re.findall(r"^'Audit\.([^']+)'",log('axioms','lean'),re.M)==flat
assert 'version 4.37.1,' in log('verify','lean')
x=len(content('evidence/lean/changes.tsv').splitlines())
y=len(log('challenge_changes','lean').splitlines())
assert x==45 and y==12 and 'PASS 148 distinct names and 57 proof challenges' in log('verify','lean')
reg('Lean',4,37,1,len(flat),*counts[:3],sum(counts[:3]),counts[3],len(db),coeffs,x,y,x+y)
# Citation order and verified publication numerals, independently of the typeset list.
ids=('1005.2386 0908.0679 1710.04531 1511.02541 1003.4773 1004.0737 1003.5357 '
     '1004.2055 2612.35122 2009.08197 2306.07095 1607.06463 1610.08519 1703.01631 '
     '1909.07983 2203.05589 2510.25823 2611.05485 1708.07198 1906.00987 1407.5301 '
     '1406.0677 1406.3379 1409.3874 1512.07245 1407.5597 1705.04370 2003.04327 '
     '2003.08398 2611.32853 2610.07166 2612.00277 2604.27980 hep-th/0206106').split()
bib=(src/'manuscript.bbl').read_text()
assert re.findall(r'arxiv\.org/abs/([^}]+)',bib)==ids
assert len(re.findall(r'\\bibitem\{',bib))==36
reg('citesA',*range(1,14));reg('citesB',*range(14,36))
pubs=[[1,12,498,501,1971],[2,13,874,876,1972]]
for i,ar in enumerate(ids,3):
    year=2002 if ar.startswith('hep') else 2000+int(ar[:2])
    pubs.append([i]+([93,'064009',2016] if i==6 else [])+nums(ar)+[year])
reg('bibA',*sum(pubs[:12],[]));reg('bibB',*sum(pubs[12:],[]))
# Check serial labels separately against the numbered display inventory.
labels=re.findall(r'\(([IVX]+)\.(\d+)\)',text)
for section,n in zip('I II III IV V VI VII VIII IX X XI XII XIII'.split(),[4,16,11,12,15,8,10,4,8,7,6,2,2]):
    assert {int(k) for s,k in labels if s==section}==set(range(1,n+1)),section
assert re.findall(r'FIG\. (\d+)\.',text)==['1','2','3']
assert re.findall(r'TABLE ([IV]+)\.',text)==['I','II','III','IV']
assert 'January 1, 2027' in text
# Page recipes are in PDF content order. Named entries above come from results.
# Literal fields below give hand-checked equation/notation, label and input receipts.
# A page number (except on the title page) is inserted separately.
expected={}
for line in content('publication/notation.tsv').splitlines():
    p,context,recipe=line.split('\t')
    p=int(p)
    E=expected.setdefault(p,[])
    for key in recipe.split():
        if key.isdigit():E.append((key,context))
        else:E.extend((v,key) for v in groups[key])
assert set(expected)==set(range(1,38))
print('page\tordinal\tdecimal_string\treceipt')
count=0
for p,page in enumerate(pages,1):
    e=([(str(p),'folio')] if p>1 else [])+expected[p]
    actual=nums(page)
    for i in range(max(len(actual),len(e))):
        assert actual[i:i+1]==[a for a,_ in e[i:i+1]],(p,i+1,actual[max(i-3,0):i+8],e[max(i-3,0):i+8])
        print(p,i+1,*e[i],sep='\t')
        count+=1
print('PASS',count,'decimal strings in',len(pages),'pages',file=sys.stderr)
