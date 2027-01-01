if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Compare reported quantities to numerical receipts. Optional Poppler layout input."""
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path
import re,sys
getcontext().prec=95
def result(k):return Path('results',k+'.log').read_text()
def rows(k,p):return [a.split() for a in result(k).splitlines() if a.startswith(p)]
def balls(l):return re.findall(r'\[([-+.e\d]+) \+/- ([-+.e\d]+)\]',l)
def src(k):return Path(k).read_text()
claims={}
signed=[]
def record(key,ref):
    claims[str(key).lstrip('+-')]=ref
def show(z,n,ref,up=None):
    v=D(str(z))
    v=v.quantize(D(1).scaleb(-n),rounding=up) if up else v.quantize(D(1).scaleb(-n))
    record(v,ref)
    return str(v)
def up(z,n,ref):return show(z,n,ref,ROUND_CEILING)
def down(z,n,ref):return show(z,n,ref,ROUND_FLOOR)
def check(t,ref):
    assert t,ref
    for v in re.findall(r'\d+(?:\.\d+)?',t):record(v,ref)
    signed.append(t)
r='independent + reconstruct'
laws={k:[a.split(),b.split()] for k,a,b in (s.split(' | ') for s in result('independent').splitlines()[:5])}
for k,(a,b) in laws.items():
    raw=rows('reconstruct',k+' F [')[0]
    assert ' '.join(raw)==k+' F ['+', '.join(a)+'] F1 ['+', '.join(b)+']'
for i in range(6):
    check(' '.join([str(i)]+[laws[name][j][i] for j in (0,1) for name in ('mean','quadrupole')]),r)
for v in laws['nu']:check(', '.join(v),r)
for j in ('1/24','1/240','1/504','1/480','1/264'):
    assert j in result('reconstruct')
    check(j,'reconstruct moments')
for name in ['pole','mean','equator','nu']:
    for label in ('alpha','lambda','dalpha','dlambda'):
        key=name+' '+label+' '
        vals=[int(row[-1]) for row in rows('reconstruct','floor55 '+key)]
        assert len(vals)==2 and vals[0]==vals[1] and vals[0]%100000
        num=D(vals[0]).scaleb(-55)
        floor=down(num,50,r)
        assert rows('independent',key)[0][2]==floor
        check(floor,r)
        if name in ('pole','equator') and label in ('lambda','dlambda'):
            check(show(num,5 if label=='lambda' else 2,r),r)
r='independent Bernstein ordinates'
for i,l in enumerate(rows('independent','separator ')):
    if i!=3:check(' '.join(down(z,6,r) for z in l[-4:]),r)
for l in rows('independent','G control'):
    lo,hi=map(D,l[-2:])
    for x in (down(lo,3,r),up(hi,3,r),down(lo-D('3.2'),2,r),up(hi+D('3.2'),2,r)):check(x,r)
assert D(190)*(1+D(200).ln())/200<D('6.023') and D(100)*(1+D(200).ln())/200<D('3.2')
for n in ('6.023','3.2'):record(n,'logarithmic budget')
r='independent rays'
for l in rows('independent','ray .69 0.002'):
    check(down(l[-2],5,r),r)
    check(up(l[-1],5,r),r)
l=rows('independent','ray .7073 1e-06 equator')[0]
check(show(l[4],14,r),r)
check(show(l[5],10,r),r)
check(down(D(l[6])*10**5,4,r),r)
check(up(D(rows('independent','ray .7073 0.0001 equator')[0][-1])*10**4,4,r),r)
r='QR sums'
for i,l in enumerate(rows('qr','sum ')):
    vals=[show(z,10,r) for z in l[12:14]]
    check(' '.join(l[1:2]+l[3:6]+[l[9],'+'+vals[0],vals[1]]),r)
    if i%2:check('(+%s, %s)'%tuple(show(x,7,r) for x in l[12:14]),r)
for row in rows('alt','sum ')[:2]:check('(+%s, %s)'%tuple(show(x,10,'alt') for x in row[12:14]),'alt')
for j,k in ((3,3),(4,3),(3,4),(4,4),(2,4)):
    check(show(rows('qr','mode ')[j][k],6,'QR mode weights'),'QR mode weights')
grid=src('flux/evidence/grid.log')
g=next(s.split() for s in grid.splitlines() if s.startswith('sum 0.002 ') and '4 3 8 5.5 0.75' in s)
for x in g[12:14]:check(show(x,5,'grid'), 'grid')
for i,l in enumerate(rows('independent','edge ')):
    check(show(l[-2],8,'edge and alt'),'edge and alt')
    if i==2:check(show(abs(D(l[-2])),6,'edge'),'edge')
for l in rows('independent','grid maximum'):check(show(l[-1],6,'grid maximum'),'grid maximum')
for l in rows('qrscan','ray '):check(show(l[3],6,'qrscan'),'qrscan')
for k in ('edge','alt'):
    assert result(k)==src('flux/evidence/'+k+'.log')
assert result('qrscan').splitlines()==src('flux/evidence/qrscan.log').splitlines()[1:]
ref=[[l.split() for l in src('flux/evidence/'+h+'-qr.log').splitlines() if l.startswith('sum ')] for h in ('arm','linux1','linux2')]
spread=max(abs(D(a[i][j])-D(b[i][j])) for a in ref for b in ref for i in range(4) for j in (12,13))
check(up(spread*10**11,2,'QR spread'),'QR spread')
mx=max(abs(D(x)) for l in rows('flux-modes','512 1e-9 ') for x in l[7:] if x!='NA')
check(up(mx*10**6,3,'flux-modes'),'flux-modes')
for l in result('direct').splitlines():assert D(l.split()[-1][:-1])<D('5e-48')
th=rows('thermal','256 .05 .95 1 8 ')[0]
for j,e,n in [(6,18,3),(10,0,7),(12,0,7),(13,18,4),(15,18,4)]:
    check(show(D(th[j])*10**e,n,'thermal'),'thermal')
r='box'
real=[balls(l.split('bound ')[1])[0] for l in result('box').splitlines() if l.startswith('real from ')][:6]
for v,rad in real:
    u=up(D(v)+D(rad),4,r)
    record(u[1:],r)
    signed.append(u[1:])
v,rad=real[0]
check(up(D(v)+D(rad),6,r),r)
assert D(v)+D(rad)<D('.142')
for l in result('box').splitlines():
    if l.startswith('low C 30 '):
        for v,rad in balls(l):
            assert D(v)+D(rad)<D('.275')
            check(up(D(v)+D(rad),6,r),r)
    if l.startswith('vertical from 3 W .5 '):
        for v,rad in balls(l):check(up(D(v)+D(rad),6,r),r)
        assert D(v)+D(rad)<D('.922')
for s in ('0.142','0.275','0.922'):record(s,'box and rational majorants')
b=D(1)-(D(1)/200)**2-(D(107)/20000)**2
check(str(b),'parameter box')
for j,n in [(2,'4.999'),(3,'6.999')]:
    assert (9+4*b*(j-1)*(j+2)).sqrt()>D(n)
    record(n,'channel minimum')
assert 8*b>D('7.999')
for s in ('7.999','1.999'):record(s,'channel minimum')
r='barrier'
for j in (3,6):check(up(rows(r,'cells ')[0][j],6,r),r)
for l in result(r).splitlines():
    if 'old/rminus' in l:check(show(l.split()[2],6,r),r)
    if l.startswith('infinity '):
        for z in l.split()[-4:]:check(up(z,3,r),r)
assert D(rows(r,'residual multiplier ')[0][-1])<27
assert D(rows(r,'coarse ')[0][-2])<D('.078')
record('0.078',r)
for l in result('forms').splitlines()[1:4]:
    v,rad=balls(l)[0]
    check(down(D(v)-D(rad),8,'forms'),'forms')
    count,failed=l.split()[2],l.split()[12]
    assert int(count)>0
assert sum(int(l.split()[2]) for l in result('forms').splitlines()[1:4])==118
for s in ['40/40','30/30','37/48']:
    f,n=s.split('/')
    assert 'count '+n+' ' in result('forms') and 'unperturbed '+f+' ' in result('forms')
    check(s,'forms')

r='adjoint256'
for line in result(r).splitlines():
    if not line.startswith('result '):continue
    triple=balls(line)
    x,y,d=[D(t[0]) for t in triple]
    rad=D(triple[2][1])
    check(' '.join([show(x,9,r),show(y,9,r),show(d,13,r)]),r)
    check(str(rad.scaleb(-rad.adjusted()))+' × 10'+str(rad.adjusted()),r)
    if line.split()[3]!='3':
        check(down(d-rad,12 if line.split()[2]=='0' else 9,r),r)
        check(up(d+rad,12 if line.split()[2]=='0' else 9,r),r)
rad=D(balls(next(l for l in result('adjoint512').splitlines() if l.startswith('result 512 1 10 ')))[2][1])
check(str(rad.scaleb(11))+' × 10-11','adjoint512')
for l in rows('angular','qr 1 10 72 .29'):check(show(l[-1],2,'angular'),'angular')
for order,e in [(84,39),(96,46)]:
    v=D(rows('legacy','256 '+str(order))[0][5][1:])
    check(show(v.scaleb(e),5,'legacy')+' × 10-'+str(e),'legacy')
for i,l in enumerate(rows('radius','qr ')):
    if i:check(show(l[6],8,'radius'),'radius')
    else:check(show(D(l[6])*10**40,5,'radius')+' × 10-40','radius')
r='independent and boundaries'
masses=rows('independent','axis ')
for i,l in enumerate(masses[:5]):
    c=D(l[2])
    check(' '.join([show(l[1],3,r),str(c.scaleb(-c.adjusted())),'× 10'+str(c.adjusted()),show(D(l[4])/10**6,2,r),show(D(l[5])/10**6,2,r)]),r)
    for (v,rad),actual in zip(balls(' '.join(rows('boundaries','charge ')[i]))[1:],l[4:]):
        assert abs(D(v)-D(actual))<=D(rad)+D("5e-11")  # second report has 18 significant digits
check(show(D(masses[5][4])-D(masses[4][4]),0,r),r)
c=abs(D(rows('stress','axis 0.999 5 ')[0][3]))
check(show(c*10**14,7,'stress'),'stress')
check(show(100*(1-c/D(masses[4][2])),2,'stress vs axis input'),'stress vs axis input')
for k in (10,16,18):
    v=next(l for l in result('axis_range').splitlines() if l.startswith(f'tail={k} q=0.999 n=14 L=6 '))
    check(show(abs(D(v.split('C=')[1]))*10**14,8,'axis_range'),'axis_range')
v=next(l for l in src('flux/evidence/axis.log').splitlines() if l.startswith('q=0.999 n=14 L=6 '))
check(show(abs(D(v.split('C=')[1]))*10**14,8,'axis reference'),'axis reference')
for l in rows('independent','corner '):
    check(show(D(l[-1])/10**8,2,r)+' × 108',r)
    if l[1]=='6':check(show(l[2],14,r),r)
check(show(balls(' '.join(rows('boundaries','nu max')[0]))[0][0],10,r),r)
vals=rows('independent','constants ')[0]
check(show(vals[1],4,r),r)
check(show(D(vals[2])/10**36,5,r),r)
for i in ('53','64','117','152','167','318','319'):
    assert i in src('proofs/formal.log')
    record(i,'formal register')
assert '4.37.1' in src('proofs/flux/lean/rebuild.log')
record('4.37','Lean version')
# The remaining values are model inputs, analytic constants, formula indices,
# axis divisions and document numbering. These are separately inventoried.
for group,items in [
('gap, spin and transmission inputs','0.0005 0.001 0.002 0.003 0.005 0.01 0.03 0.05 0.20 0.245 0.29 0.4 0.45 0.50 0.5 0.55 0.6 0.65 0.69 0.7073 0.73 0.75 0.85 0.915 0.936 0.95 0.98 0.999 1.025 1.07 5.5 100 190 200 300'),
('analytic constants and mass prescription','0.016 0.0665 0.09 0.61 0.64 1.03 1.04 1.1 63 91 103 106 107 108 112 173 178 179 199 244 420 800 2461 4761 5239 20000 40000 60000'),
('series and meshes','54 84 96 150 162 256 320 512 2048 4096 8192 310'),
('figure tick','0.1 0.10 0.15 0.2 0.25 0.3 0.67 0.68 0.70 0.71 0.72 1.0 1.5 2.0 75'),
('date','2027')]:
    for v in items.split():claims.setdefault(v,group)
assert 107*107+100*100==21449 and 69**2==4761 and 100**2-4761==5239
from fractions import Fraction
assert Fraction(107,100)*(Fraction(1,30)+Fraction(1,200))==Fraction(2461,60000)
assert 2*20*21//2==420 and (10-1)*(10+2)==108
assert sum(1 for _ in rows('qrscan','env '))==25
# Independent arithmetic for the analytic estimates and grid specifications.
assert Fraction(1,12)**2+Fraction(8,63)==Fraction(15,112)
assert 1-D('.6')**2==D('.64') and (D('.6')/2)**2==D('.09')
assert D('.6')**2+D('.5')**2==D('.61')
assert D(3)/199/(1-D('.6')*3/199)**2<D('.016')
assert 1+D(2)*3/199+D('.61')*(D(3)/199)**2<D('1.04')
assert 1+2*D(3)/199+5*(D(3)/199)**2<D('1.1')
assert 200**2==40000 and 40*20==800 and 2*(30-4)==52
assert Fraction(3,2)*10==15 and 2*((Fraction(8,3)+Fraction(15,4))*15+Fraction(4,3))<244
assert 51*((D(2)+D(420)/D('.4'))/199).exp()<10**6
assert result('defect').count('179 paired coefficient tests PASS')==4 and 178+1==179
assert '1.03 unperturbed' in result('forms')
assert 'range(310)' in src('independent.py') and 'range(174)' in src('independent.py')
assert 'real(j,2048)' in src('tower/src/box.py') and 'N=4096' in src('tower/src/box.py')
assert result('barrier').find('cells 8192')>=0
import itertools
assert set((D(l[1]),D(l[2])) for l in rows('qrscan','env '))==set(itertools.product(
    map(D,'.005 .003 .002 .001 .0005'.split()),map(D,'.85 .915 .98 1.025 1.07'.split())))
assert all((z[1],z[3]) in [('0.002','0.69'),('0.01','0.73')] for z in rows('qr','sum '))
assert all(len(rows('legacy',str(b)+' '+str(n)+' '))==1 for n in (84,96) for b in (256,320,512))
assert D(rows('independent','corner 10 ')[0][2])==D('.0665')
assert 8*b-6>D('1.999')
assert 'floor55' in result('reconstruct')
for k in (118,):record(k,'projected form count')
for k in range(51):record(k,'elementary index, exponent or analytic factor')
for k,v in [('91','stacked fraction 1/9'),('02','S_0 squared'),('103','10^3 figure scale'),('1055','10^55'),('309','30^9'),('1036','10^36')]:record(k,'layout: '+v)
def compact(s):return re.sub(r'\s+','',s.replace('−','-').replace('–','-'))
def tokens(line):
    return re.finditer(r'\d+\.\d+|(?<!\w)\.\d+|\d+',line)
if len(sys.argv)>1:
    # Input generated by pdftotext -layout. The bibliography is checked
    # against the public reference list, independently of numerical results.
    t=Path(sys.argv[1]).read_text()
    bib=Path(sys.argv[2]).read_text()
    body,refs=t.split('[1] Alan L. Dudley')
    for s in signed:
        assert compact(s) in compact(body),s
    codes=re.findall(r'arXiv:([a-z0-9./-]+)',bib)
    assert len(set(codes))==len(codes)==44
    assert all(v in refs for v in codes)
    assert len(re.findall(r'\[\d+\]',refs))==48
    pages=t.rstrip('\f').split('\f')
    buf=['page\tline\tcolumn\ttoken\tevidence']
    inrefs=False
    for page,raw in enumerate(pages,1):
        for i,line in enumerate(raw.splitlines(),1):
            if '[1] Alan L. Dudley' in line:inrefs=True
            for hit in tokens(line):
                v=hit[0]
                left,right=line[:hit.start()],line[hit.end():]
                if line.strip()==str(page) and i<=3: tag='pagination'
                elif inrefs:
                    assert v in bib or (v.isdigit() and int(v)<=49),(page,i,v)
                    tag='bibliographic record or citation number'
                elif re.search(r'\[[\d,\s–-]*$',left) and re.match(r'[\d,\s–-]*\]',right) and v.isdigit() and 1<=int(v)<=49:tag='citation or interval index'
                elif re.search(r'\([IVX]+\.$',left):tag='equation or cross-reference'
                else:
                    tag=claims.get(v)
                    assert tag,(v,page,i,line)
                    if page==9 and '1/24,' in line and hit.start()<line.index('respectively'):tag='reconstruct moments'
                    if (page==9 and ('457/80640' in line or '5353/40320' in line)) or (page==10 and re.search(r'^[ ]*[0-5] +[−0-9]+/\d+',line)):
                        tag='independent + reconstruct'
                    if page==10 and v=='52' and '309' in line:tag='exponential tail'
                    if page==31 and ('0.945278535' in line or '0.944461193' in line or '0.571476126' in line or '0.570928487' in line):tag='adjoint256'
                    if page==33 and any(x in line for x in ('1.688','9.932','1.278','1.449','5.723')):tag='independent and boundaries'
                    if page==15 and ('329 +' in line or '600 +' in line or '608 +' in line):tag='QR sums'
                    if page==31 and v=='64':tag='residual multiplier allowance'
                    if page==17 and v=='100':tag='figure tick'
                    if v=='108' and page!=30:tag='layout: 10^8'
                    if v=='106' and '106/' not in line:tag='layout: 10^6'
                buf.append(f'{page}\t{i}\t{hit.start()+1}\t{v}\t{tag}')
    ledger='\n'.join(buf)+'\n'
    if len(sys.argv)>3:assert ledger==src(sys.argv[3]),'numeric inventory differs'
    print(ledger,end='')
    print(len(buf)-1,'numeric tokens;',len(signed),'value or grouped display tests;',len(codes),'arXiv identifiers',file=sys.stderr)
else:
    print('Numerical receipt calculations passed. Supply Poppler layout text and references.bib to check typesetting.')

