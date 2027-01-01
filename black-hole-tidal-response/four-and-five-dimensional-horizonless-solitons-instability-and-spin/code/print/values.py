"""Recompute the quantities used for reporting and the figure coordinates."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
from flint import arb as R, ctx
from pathlib import Path
from fractions import Fraction as Q
import re,sys,ast,collections
ctx.prec=384
ctx.threads=1
paper=Path(sys.argv[1])
tex=(paper/'manuscript.tex').read_text()
logs=[Path('receipts/calculations/'+t+'.log').read_text() for t in ('primary','secondary')]
L=logs[0]
values={}
def evidence(tags,key):
    for a in tags.split():
        values[a]=key
def exact(key,test,tags=''):
    assert test,key
    evidence(tags,key)
    print(key,'PASS',tags)
def rounded(key,decimal,x):
    val=R(decimal)
    places=len(decimal.split('.')[1])
    assert abs(x-val)<R(1)/(2*10**places),(key,decimal,x)
    assert decimal in tex
    evidence(decimal,key)
    print(key,decimal,x.str(44))
def asball(s):
    v,e=s.split(' +/- ')
    return R(v)+R(0,R(e).upper())
pairs=[(0,'-8.205','-8.204','6.767','6.768',45),
       (1,'-7.020','-7.018','5.789','5.791',44),
       (2,'-1.575','-1.572','11.22','11.25',56)]
for i,log in enumerate(logs):
    direct=re.findall(r"left minus right y'/y \[([^\]]+)\]",log)
    other=re.findall(r'difference \[([^\]]+)\]',log)
    assert len(direct)==len(other)==8
    for ix,a,b,c,d,p in pairs:
        vs=direct if ix==0 else other[4*(ix-1):4*ix]
        for j,s in enumerate(vs):
            lo,hi=(a,b) if j%4<2 else (c,d)
            assert R(lo)<asball(s)*10**p<R(hi)
        exact('signed row '+str(ix),('['+a+','+b+']' in tex and '['+c+','+d+']' in tex), ' '.join(x.lstrip('-') for x in (a,b,c,d)))
    steps,bd,num=re.search(r'steps (\d+) largest weighted bound \[([^\]]+)\] tighter lower numerator (\d+)',log).groups()
    exact('weighted row',asball(bd)<R('0.559') and int(steps)==1156,'0.559 1156')
    lower,upper,rounded40=[ast.literal_eval(line.split('=',1)[1].strip()) for line in Path('A/src/endpoints.py').read_text().splitlines()]
    assert log.count('M Omega '+lower)==log.count('M Omega '+upper)==2
    refined='0.'+num
    assert len(num)==58 and log.count('x ['+refined)==2 and log.count('x [0.'+str(int(num)+1))==2
    assert Q(upper)-Q(lower)==Q(1,10**46)
    assert Q(lower)<Q(refined)<Q(refined)+Q(1,10**58)<Q(upper)
    assert all(abs(Q(x)-Q(rounded40))<Q(5,10**41) for x in (lower,upper))
    exact('shooting brackets',all(x in tex for x in (lower,refined,rounded40)),lower+' '+refined+' '+rounded40)
    assert R('0.76')<16*R(lower)**2<16*R(upper)**2<R('0.78')
    assert all(q in log for q in ['bits 256 N 240','bits 512 N 410','mesh 201 steps, match 3, outer 97',['384 300','448 340'][i]])
    assert log.count('positive coefficients 8+11, harmonic vs paired vs expanded and CTC points 196 PASS')==3
    assert log.count('ALL FINITE BALL TESTS PASS')==2
exact('propagation meshes',4*81-3==321 and 2**6+1==65,'0.76 0.78 321 80 81 97 240 410 300 340 384 448 256 512')
exact('backward contraction',2*Q(1,2)-Q(1,20)==Q(19,20) and 2*Q(3,4)-Q(1,20)==Q(29,20),'19 29')
exact('initial steps',2**6==64 and 2**4==16 and 'range(-6,6)' in Path('independent/radial.py').read_text() and 'grid(-4,0)' in Path('A/src/mode.py').read_text(),'64')
rounded('earlier radial scale' ,'0.876',4*R(lower))
exact('direct integrals','direct H,N -10355741012/15015 13492256842/15015' in L and 'trial quotient OK' in L and Q(10355741012,13492256842)==Q(5177870506,6746128421),'10355741012 13492256842 15015 5177870506 6746128421')
x=(R(5177870506)/6746128421).sqrt()/4
rounded('variational rate','0.2190222817048455',x)
exact('strict rate',x>R('0.219022'),'0.219022')
exact('trial parameters',all(k in Path('independent/results.py').read_text() and k in tex for k in ['1000','521','793','355']),'1000 521 793 355')
rounded('circle radius','118.130003',80*R('1.3271244')*10**20/(299792458**2*1000))
evidence('299792458 1.3271244','IAU conversion and SI light speed')
for a,x in enumerate(('372.0238','744.0476','1116.0714'),1):
    q=Q(5*a,96)*Q(4,7)*12500
    assert q==Q(15625*a,42) and 'GW ratio '+str(q) in L
    rounded('phase ratio '+str(a),x,R(q.numerator)/q.denominator)
    if a==1: assert q>Q(x)
exact('dipole flux',Q(5,96)*3==Q(5,32) and Q(5,96)*2==Q(5,48) and Q(5,168)*2==Q(5,84) and Q(5,168)*3==Q(5,56),'15625 168 84 96 48 56 42')
exact('flux moment',(Q(4,9)-Q(4,3))/3==-Q(8,27),'27')
rounded('bolt supremum','0.5358983849',4-2*R(3).sqrt())
rounded('bolt Kerr bound','0.1962615683',1/(R(6).sqrt()+R(7).sqrt()))
rounded('STU supremum','0.6495190528',3*R(3).sqrt()/8)
f=lambda x:2*x*(x*x-3)/(3*x*x-1)**2
g=lambda y:8*y**3/(3*y*y-1)**2
b=(4+R(17).sqrt()).sqrt()
rounded('STU Kerr optimum','0.0534727256',f(b))
y=Q(7,4)
mass=(y*y-3)*(3*y*y-1)/(8*y*y)
sep2=16*y/(y*y-3)**2
j=2/sep2
assert sep2==7168 and mass==Q(131,6272) and j==Q(1,3584)
assert g(y)==j/mass**2==Q(10976,17161) and -mass**2/j**2==-Q(274576,49)
assert 2*y/(y*y+1)==Q(56,65) and (y*y-1)/(y*y+1)==Q(33,65)
rounded('STU rational spin','0.6395897675',g(R(7)/4))
exact('STU witness','precision exact Q M 131/6272 J 1/3584 chi 10976/17161 kappa -274576/49' in L,'7168 131 6272 3584 10976 17161 274576 49 33 65')
coeffs=['6403/1568','213379/50176','274625/1605632','274625/3211264']
for q in coeffs:
    n,d=q.split('/')
    assert q in L and '{'+n+'}{'+d+'}' in tex
    evidence(n+' '+d,'STU quartic expansion')
exact('round unit tube',Q(27,8)/8==Q(27,64) and 'tube normalization OK' in L)
exact('witness comparisons',(4-g(y))**2<12 and 64*g(y)**2<27)
exact('unequal boost mass and current',(5+9*(Q(5,4)**2+Q(13,12)**2-1))/2==Q(165,16) and 6*Q(5,4)*Q(13,12)==Q(65,8),'165')
for k,target in [(2,'2295225/1755904'),(3,'61971075/56188928')]:
    x=Q(1,100)
    exact('edge '+str(k),Q(k*k,k*k-1)*27*(1+x)**2/(3+4*x)**3==Q(target)>1 and target in L and target in tex,target.replace('/',' ')+' 100')
def jm(k,n):
    h=k+2*n
    a=R(k*k-1).sqrt()
    b=R(h*h-1).sqrt()
    t=((b-a)/(b+a)).root(3) if n else R(0)
    return h/b*(1+t**3)/(1+t*t).sqrt()**3
rounded('JMaRT fixed integers','0.7568183162',jm(2,1))
sp=(paper/'spins.tex').read_text()
for n,group in zip((0,1,3),re.findall(r'\\foreach \\k/\\v in \{([^}]+)\}',sp),strict=True):
    points=group.split(',')
    for k,item in zip(range(2,13),points,strict=True):
        u,v=item.split('/')
        assert int(u)==k and abs(R(v)-jm(k,n))<R('0.0000000005')
    print('JMaRT figure',n,len(points))
for formula,degree,end,group in zip((g,f),(100,130),(3,6),re.findall(r'plot coordinates \{([^}]+)\}',(paper/'pair.tex').read_text()),strict=True):
    sqrt3=R(3).sqrt()
    for i,pt in zip(range(degree+1),group.strip().splitlines(),strict=True):
        u,v=pt[1:-1].split(',')
        x=sqrt3+(end-sqrt3)*i/degree
        assert abs(R(u)-x)<R('0.00000005') and abs(R(v)-formula(x))<R('0.000000005')
    print('STU curve',degree+1)
rod=(paper/'rods.tex').read_text()
assert '1.333333' in rod and '-.333333' in rod and Q(4,3)-Q('1.333333')<Q(1,10**6)
assert Q(268-68,568-68)==Q(148-68+568-448,568-68)==Q(2,5)
exact('rod controls and shares',True)
for tag in ('60','72','219','37','15'):
    assert (tag+' residuals containing zero') in L
exact('sample counts',60+72+219+37+15==403,'60 72 219 37 15 403 196')
exact('mutation counts',L.count('\nREJECT ')==36 and L.count('normal rc=1')==12 and L.count(' -O rc=1')==12 and L.count(' -OO rc=1')==12 and L.count('REJECTED at ')==10,'36')
lean=Path('receipts/lean')
names=(lean/'names').read_text().splitlines()
assert len(set(names))==len(names)==270
for side,ns,n in [('A',[37,38,35,10],120),('B',[38,28,32,12,13,11,9,2,2,3],150)]:
    counts=[]
    for src in Path(side,'lean').glob('*.lean'):
        count=len(re.findall(r'^theorem ',src.read_text(),re.M))
        assert re.search(r'& '+src.stem+r' & '+str(count)+r' &',tex)
        counts.append(count)
    assert sorted(ns)==sorted(counts) and sum(ns)==n
    print(side,'module counts',ns,n)
assert 'COUNTS 270 distinct 270 stripped 270' in (lean/'joint.log').read_text()
assert (lean/'joint.log').read_text().count('depends on axioms: [propext, Classical.choice, Quot.sound]')==270
assert (lean/'A/lean/mutations.log').read_text().count('⊢ False')==40
assert (lean/'B/lean/mutation-summary.log').read_text().count('REJECTED')==57
evidence('120 150 270','formal inventory')
for v in ['4.37.1','1.14.0','0.9.0','3.6.0']:
    assert v in L+(lean/'run.log').read_text()
    evidence(v,'tool versions')
Path('numbers.tsv').write_text(''.join(i+'\t'+k+'\n' for i,k in sorted(values.items())))
print('PASS computations, figures, and receipt counts')
