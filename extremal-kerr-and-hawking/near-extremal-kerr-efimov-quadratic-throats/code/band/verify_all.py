#!/usr/bin/env python3
"""Verify the frozen bundle."""
import os,sys,hashlib,subprocess,re,json,tempfile,shutil
from decimal import Decimal as D, getcontext
from pathlib import Path
sys.dont_write_bytecode=True
BASE=Path(__file__).resolve().parent
HOSTS=('studio','hetzner2','hetzner3')
def digest(folder):
    h=hashlib.sha256()
    for p in sorted((BASE/folder).iterdir()):
        h.update(p.name.encode()+b'\0'+p.read_bytes()+b'\0')
    return h.hexdigest()
os.chdir(BASE)
getcontext().prec=86
def need(test,label):
    if not test:raise ValueError(label)
archived,current=json.loads((BASE.parent/'versions.json').read_text())['band']
need(digest('src')==current,'band sources')
def exact():
    env=dict(os.environ,SYMPY_GROUND_TYPES='python',PYTHONDONTWRITEBYTECODE='1')
    for name in ['identities','rn']:
        out=subprocess.check_output([sys.executable,'checks/'+name+'.py'],env=env)
        if name=='rn':need(out==Path('evidence/rn.log').read_bytes(),'RN minor replay')
        print(out.decode().splitlines()[-1])
    q=json.loads(Path('checks/inspire.json').read_text())
    need(all(n==len(hits) and n>0 for n,hits in q['searches'].values()),'search snapshot')
    need(q['ids']['2610.40780'][0]=='3220990','INSPIRE reference')
def lean(folder):
    src=Path('../formal/NHKN.lean').read_text()
    log=(folder/'lean.log').read_text()
    need(log.startswith('SOURCE_TREE '+'bc74f428b434eb7ebedadb6f746eb724a3d6da161e57fe9488086604fe9a91d8'+'\nLean (version 4.37.1,'),'Lean build')
    need('SOURCE '+hashlib.sha256(src.encode()).hexdigest() in log,'mutation inputs')
    need(not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|sorryAx)\b',src+log),'proof audit')
    proofs=re.findall(r'^theorem (\w+)',src,re.M)
    audited=re.findall(r"^'NHKN\.(\w+)' depends on axioms: \[(.*?)\]$",log,re.M)
    need(sorted(proofs)==sorted(n for n,_ in audited) and len(proofs)>=28,'axiom coverage')
    need(all(set(x.split(', '))<={'Classical.choice','propext','Quot.sound'} for _,x in audited),'nonstandard axiom')
    cases=re.findall(r"^\('([a-z_]+)',",Path('../formal/mutations.py').read_text(),re.M)
    failures=re.findall(r'^REJECT (\w+) .*Mutant.lean:\d+:\d+: error',log,re.M)
    need(cases==failures and len(set(cases))==20 and 'BASELINES 20' in log and
         log.strip().endswith('REJECTED 20 OF 20'),'live mutation evidence')
    print('Lean',len(proofs),'theorems,',len(cases),'negative controls')
def ball(s):
    need(s.startswith('[') and s.endswith(']'),'unbracketed ball')
    mid,err=('0 '+s[1:-1] if s.startswith('[+/- ') else s[1:-1]).split(' +/- ')
    mid,err=D(mid),D(err)
    need(mid.is_finite() and err.is_finite() and err>=0,'malformed ball')
    return mid-err,mid+err
def one(lines,key):
    vals=[l[len(key):] for l in lines if l.startswith(key)]
    need(len(vals)==1,key)
    return vals[0]
def check_block(block,bits):
    lines=block.splitlines()
    need(lines[0].startswith('BITS '+bits+' FLINT 3.'),'precision')
    bounds={}
    for key,center,rad in [
      ('KERR_LO','0.340103460775764239128112659357882951674','5e-40'),
      ('KERR_HI','2.41558393609534471209338035958324675748','3e-39'),
      ('AREA_ZERO','0.889672746939856200651036367872305660034445644','2e-46'),
      ('PHYSICAL_BF','0.36019533655300626095961363224','4e-30'),
      ('GHOST_H2','78.55549','4.4e-6')]:
        lo,hi=ball(one(lines,key+' '))
        need(D(center)-D(rad)<=lo<=hi<=D(center)+D(rad),key)
        bounds[key]=(lo,hi)
    for k in ['GHOST_BF (0.2421809544,0.2421809546) boxes ','KERR_COVER ','GHOST_AT_PHYSICAL ',
              'AREA_ENDS -241/45 -196/45 19/90 jump +1','RN_D positive','SHIFT RN -2 Kerr 0 R2 0',
              'INNER steps ','OUTER steps ']:one(lines,k)
    need(one(lines,'KERR_COVER ')=='64 boxes','angular cover')
    need(one(lines,'GHOST_BF (0.2421809544,0.2421809546) boxes ')=='33','ghost cover')
    left,right=one(lines,'GHOST_AT_PHYSICAL ').split('] [')
    need(ball(left+']')[1]<0<ball('['+right)[0],'same azimuth')
    phases=[]
    for key,steps in [('INNER',282),('OUTER',1149)]:
        angle,deriv=one(lines,f'{key} steps {steps} angle ').split(' dL ')
        need(max(map(abs,ball(deriv)))<D('1e-8'),'phase slope')
        phases.append(ball(angle))
    anchors={2:[35,241],3:[35,100,208,241],4:[35,60,120,190,224,241],
             6:[35,44,62,125,198,219,234,241],8:[35,40,47,63,97,133,170,200,220,231,237,241]}
    for d,n in [(2,1),(3,3),(4,5),(6,7),(8,11)]:
        row=one(lines,'SCAN 1e-'+str(d)+' ').split()
        need(row[-2:]==['lower',str(n)] and len(row)==n+3,'counts')
        masses=[int(x[:-1]) for x in row[:-2]]
        need(masses==anchors[d] and all(x[-1]=='-+'[i%2] for i,x in enumerate(row[:-2])),'signs')
    ds=[l for l in lines if l.startswith('KERR_D ')]
    need(len(ds)==3,'outside checks')
    for i,(l,m) in enumerate(zip(ds,['0.30','2.50','2.30'])):
        need(D(l.split()[1].lstrip('['))==D(m),'control mass')
        a,b=ball(l[l.rfind('['):])
        need(a>0 if i<2 else b<0,'outside sign')
        bounds[m]=(a,b)
    nu,fac=map(ball,one(lines,'NU ').split(' FACTOR '))
    need(nu[0]>0 and fac[0]>1059 and fac[1]<1060,'Efimov factor')
    need(nu[0]**2<=-bounds['2.30'][0] and nu[1]**2>=-bounds['2.30'][1],'nu consistency')
    pi=D('3.141592653589793238462643383279502884197169399375105820974944592')
    need((pi/nu[1]).exp()<=fac[1] and (pi/nu[0]).exp()>=fac[0],'factor cross-check')
    bounds['factor']=fac
    need(max(abs(z-D('1059.66430349092888225')) for z in fac)<D('1e-17'),'factor precision')
    inner,outer=phases
    H=1000*(D(2)**-47+D(2)**-160)
    temps=[('1.5429803877e-65','1e-75'),('1.4561030155e-68','6.2e-79'),
           ('1.3741172659e-71','7.3e-82'),('1.2967477166e-74','5.5e-85'),
           ('1.2237344528e-77','6.7e-88')]
    prev=None
    for n in range(14,19):
        row=one(lines,'KERR_T '+str(n)+' L ')
        l,rest=row.split(' T ');r=rest.split(' ratio ')
        L,T=ball(l),ball(r[0])
        bounds['T'+str(n)]=T
        need(T[0]>0 and T[1]/T[0]<D('1.000000001'),'temperature width')
        temp=lambda v:1/(4*pi*(v.exp()+1))
        need(temp(L[0])>=T[0] and temp(L[1])<=T[1],'temperature map')
        # Rounded chart angles widen the reconstructed box very slightly.
        low=(n*pi+outer[0]-inner[1]-2*H)/nu[1]+72*D(2).ln()
        high=(n*pi+outer[1]-inner[0]+2*H)/nu[0]+72*D(2).ln()
        need(L[0]<=low<=high<=L[1],'phase lift')
        center,radius=map(D,temps[n-14])
        need(center-radius<=T[0]<=temp(high)<=temp(low)<=T[1]<=center+radius,'temperature bound')
        if prev:
            ratio=ball(r[1])
            need(ratio[0]<=prev[1]/T[0] and ratio[1]>=prev[0]/T[1],'ratio consistency')
            need(prev[0]>T[1] and max(abs(x/y-1) for x in ratio for y in fac)<D('1e-10'),'ratio')
        prev=T
    return bounds
def numerics(folder):
    joint={}
    for host in HOSTS:
        log=(folder/(host+'.log')).read_text()
        need(log.startswith('SOURCE_TREE '+archived+'\n') and log.endswith('COMPLETE\nCLEAN\n'),'tree or cleanup '+host)
        need('BUILD release -O3' in log and '-fsanitize=address,undefined' in log and '-ftrapv' in log,'compiler')
        need(not re.search('FAIL|ERROR|warning:|runtime error|nan|infinity|Sanitizer|\\x00',log),'run diagnostics '+host)
        blocks=re.findall(r'RUN (release|sanitize) (256|512)\n(.*?)COMPLETE\n',log,re.S)
        need([(m,b) for m,b,_ in blocks]==[(m,b) for m in ['release','sanitize'] for b in ['256','512']],'run coverage')
        for mode,bits,block in blocks:
            for k,(a,b) in check_block(block,bits).items():
                l,h=joint.get(k,(a,b))
                joint[k]=max(l,a),min(b,h)
                need(joint[k][0]<=joint[k][1],'cross-run disagreement '+k)
        print(host,'release + sanitized at 256 and 512 bits')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Python assertions must be enabled')
    exact();lean(Path('evidence'));numerics(Path('evidence'))
