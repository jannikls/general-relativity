"""Read-only validation of the portable research package. No remote calls."""
if not __debug__: raise SystemExit("Unoptimized Python required")
import sys,os,subprocess
sys.dont_write_bytecode=True
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
import json,re,math
from decimal import Decimal
from fractions import Fraction as Q
from diagnostics import need,provenance,scattering,evolution,convergence
from personal import digest,jobs
from replay import FLAGS,BUILDS,TASKS,SOURCES
HERE=Path(__file__).resolve().parent

def inventory():
    out=[]
    for p in sorted(HERE.rglob('*')):
        name=p.relative_to(HERE).as_posix()
        need(not p.is_symlink() and not re.search(r'[\r\n\\]',name),name)
        if p.is_dir() or name=='SHA256SUMS':continue
        need(p.is_file(),name)
        out.append(f'{digest(p.read_bytes())}  {name}\n')
    return ''.join(out).encode()

def refuse():
    for flag in ('-O','-OO'):
        for p in sorted(HERE.rglob('*.py')):
            r=subprocess.run([sys.executable,'-B',flag,str(p)],capture_output=True,timeout=15)
            need(r.returncode==1 and not r.stdout and r.stderr==b'Unoptimized Python required\n',(p,flag,r))
        print('PASS explicit',flag,'refusal for every Python file')

def evidence():
    record=json.loads(Path('replay.json').read_text())
    need(record['workspace']=='jannik-21093' and record['profile']=='personal' and
         re.fullmatch('ap-[A-Za-z0-9]+',record['app']) and record['platform'][0]=='x86_64','workspace')
    need(record['flags']==FLAGS and record['builds']==BUILDS,'compiler flags')
    need(record['sources']=={k:digest(Path(k).read_bytes()) for k in SOURCES},'replayed source mismatch')
    paths=[jobs(t)[2] for t in TASKS]+['symbolic.log','cells.txt']
    need(record['files']=={k:digest(Path(k).read_bytes()) for k in paths},'combined hashes')
    sym=Path('symbolic.log').read_text().splitlines()
    need(len(sym)==12 and all(l.startswith('PASS ') for l in sym) and 'ten Ricci entries' in sym[-1],'Ricci check')
    expected={}
    for task in TASKS:
        blocks=provenance(task)
        for i,(arg,b) in enumerate(zip(jobs(task)[1],blocks,strict=True)):
            expected[f'{task}/{i}']=[arg,len(b),digest(b),digest(b)]
    need(len(expected)==177 and expected==record['pairs'],'release or sanitizer provenance')
    print('PASS source and data hashes and all 177 paired job records on',record['workspace'],record['app'])

def analytic():
    # The limits follow from the exact formulas. Check both row orders and
    # determinants as rational identities at enough d to determine the
    # cleared polynomials of degree <= 2.
    for d in (Q(1,4),Q(1),Q(3,2)):
        rm,rp=1-d/2,1+d/2
        for ell in (2,3):
            e=(-1)**ell
            h=-math.prod(range(ell-1,ell+3))//2
            R=Q(2*e,h)
            H=2*e*h*d*d/(16*rp*rm)
            need(e+R*h*d/(4*rm)==e/rm and -1/(rp*rm)+R*H==-1,'traveling limits')
            need(rm/rp+64*rm**2*H**2/(d**2*(2*h)**2)==1/rp**2,'positive spin identity')
            need(e/rm*(-rm/rp)==-e/rp,'spin flip')
    # Small-spin induction budgets, Schur gap and paired tail factor.
    need(128*(Q(1,512)+Q(1,512**2))<1 and 2+5+16+15+10+25<130,'event')
    need(33+24//3==41 and 41*3+7<200 and (5+108+60)*2048<10**6,'ODE')
    need(16*10**24<10**30 and 10**5*10**24<10**32,'derivatives')
    need(Q(3,4)*(1+Q(2,400))**5<Q(4,5) and 6*400+48<10*(400+4),'tail')
    for j,k in [(262,10),(38,1)]:need(441<k*(j*(j+1)-63),'Schur')
    # Optical data. Integral t|power'|^2 by the elementary beta integral.
    for b in (6,7):
        need(b*b*(Q(1,2*b)-Q(1,2*b+1))==Q(b,2*(2*b+1))<Q(1,4),'power')
    need(Q(428,100)**2>Q(73,4) and Q(45,100)**2*(Q(1,2)+Q(428,300))**2<Q(76,100),'optical')
    # Dimensionless prefactors of the rescaled Raychaudhuri kernel and mass.
    # Integral of exp(-k s) from 0 to infinity is 1/k for k>0.
    for k in (Q(1,7),Q(1),Q(5)):
        theta=-1/k
        need(k*theta==-1 and -Q(1,2)*theta/8==1/(16*k),'Hawking normalization')
    for i in range(5):
        need(sum(w*j**i for j,w in enumerate((15,-40,45,-24,5),2))==int(i==0),'Kerr stencil')
    print('PASS rational identities, analytic budgets, optical constants and curvature stencil')

def main():
    os.chdir(HERE)
    need(Path('SHA256SUMS').read_bytes()==inventory(),'code manifest or inventory')
    refuse()
    evidence()
    analytic()
    modes,cells=scattering()
    for row in Path('cells.txt').read_text().splitlines():
        i,m,x,y=row.split()
        lo=cells.pop((int(i),int(m)))
        need(all(a<b<1 for a,b in zip(lo,map(Decimal,(x,y)))),row)
    need(not cells,'independent cell coverage')
    print('PASS 160 signed modes, 80 spin pairs, 36 axis tests, four static matrices, five Gamma limits')
    print('PASS all 32 intervals, 186 separate majorants and three weighted edge pairs')
    runs,cuts=evolution()
    need(len(runs)==81 and len(cuts)==1701,'grid coverage')
    need(Path('convergence.csv').read_bytes()==convergence(runs,cuts).encode(),'convergence table')
    need(len([a for a in runs if a[-1]==64])==27,'configuration count')
    print('PASS 81 grids, 1701 cuts, 27 triples, five RMS tests, both refinements, six Kerr controls')
    need(Path('SHA256SUMS').read_bytes()==inventory(),'changed during verification')
    print('PASS standalone code manifest',len(inventory().splitlines()),'files')
if __name__=='__main__':main()
