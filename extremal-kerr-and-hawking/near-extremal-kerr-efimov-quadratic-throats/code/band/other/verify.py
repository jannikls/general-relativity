#!/usr/bin/env python3
"""Offline audit by default."""
import sys
sys.dont_write_bytecode=True
import concurrent.futures,hashlib,json,re,subprocess,tempfile
from decimal import Decimal as D,getcontext
from pathlib import Path
here=Path(__file__).resolve().parent
T=here.parent
hosts=('hetzner2','hetzner3','studio')

getcontext().prec=95
pin='26e29626db6838815cbaac61c319eb57986bec707410871f2c04268c750f7490'
pi=D('3.1415926535897932384626433832795028841971693993751058209749445923078164062862')
events=here/'evidence'
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def py(file,cwd,*args):
    return subprocess.check_output([sys.executable,'-B',file,*args],text=True,cwd=cwd)
def balls(line):
    out=[]
    for item in re.findall(r'\[([^\]]+)\]',line):
        a,b=item.split('+/-')
        a,b=D(a.strip() or 0),D(b)
        assert a.is_finite() and b.is_finite() and b>=0
        out.append((a-b,a+b))
    return out
def one(block,key):
    [row]=[s for s in block.splitlines() if s.startswith(key+' ')]
    return row
def numbers(folder):
    shared={}
    def add(key,pair):
        lo,hi=pair
        a,b=shared.get(key,pair)
        shared[key]=(max(a,lo),min(b,hi))
        assert shared[key][0]<=shared[key][1],key
    for h in hosts:
        log=(folder/(h+'.log')).read_text()
        assert log.endswith('COMPLETE\nCLEAN\n') and not re.search('ERROR|warning:|runtime error|nan|infinity',log)
        for f in ('independent.cpp','rn.hpp','gauge.hpp','radial.hpp','frame.inc'):
            assert 'INPUT '+f+' '+(sha(here/f) if f!='independent.cpp' else '4cd632e16029bfa5d106a6b4d03f66a4fe443bdea72fee486896684b326c2826')+'\n' in log
        blocks=re.findall(r'BITS (\d+) FLINT 3\.\S+ THREADS 1\n(.*?)COMPLETE\n',log,re.S)
        assert [x for x,_ in blocks]==['256','512']
        for bits,block in blocks:
            for tag in ('COVER','GHOST_COVER','DOMINANCE'):
                assert int(one(block,tag).split()[1])>0
            assert 'RN Cotton exact grid 37 37 10 low 37x4 37x8 gauge 2 Ward OK' in block
            assert re.fullmatch(r'SHIFT RN -2\.0+ Kerr 0 R2 0',one(block,'SHIFT'))
            for tag,center,radius in (
              ('LOW','0.3401034607757642391281126593578829516744','5e-41'),
              ('HIGH','2.415583936095344712093380359583246757482','5e-40'),
              ('AREA','0.889672746939856200651036367872305660034445644','2e-46'),
              ('PHYSICAL','0.36019533655300626095961363224','4e-30'),
              ('D30','0.0474807952676202919117933917451294897','5e-38'),
              ('D250','0.165110117033605828458962017944451032','3e-37'),
              ('D230','-0.203408587909609568347324905339240008','7e-38'),
              ('FACTOR','1059.66430349092888225','5e-18'),
              ('NU','0.451008412238186049942891432091340279','2e-38'),
              ('GHOST_H2','78.55549','4.4e-6')):
                p=balls(one(block,tag))[0]
                assert max(abs(z-D(center)) for z in p)<D(radius),tag
                add(tag,p)
            for tag in ('GHOST_SIGNS','SAME_M'):
                a,b=balls(one(block,tag))
                assert a[1]<0<b[0]
                add(tag+'a',a);add(tag+'b',b)
            lin=balls(one(block,'GHOST_H2'))[1]
            assert lin[0]<=0<=lin[1] and lin[1]-lin[0]<D('1e-5')
            nu,fac=shared['NU'],shared['FACTOR']
            assert nu[0]**2<=-shared['D230'][0] and nu[1]**2>=-shared['D230'][1]
            assert (pi/nu[1]).exp()<=fac[1] and (pi/nu[0]).exp()>=fac[0]
            phases=[]
            for tag in ('INNER','OUTER'):
                angle,slope=balls(one(block,tag))
                assert max(map(abs,slope))<D(2)**-30
                phases.append(angle);add(tag,angle)
            H=1000*(D(2)**-61+D(2)**-205)
            temp=lambda l:1/(4*pi*(1+l.exp()))
            prev=None
            for i in range(1,6):
                L,Z=balls(one(block,'ROOT '+str(i)))
                add('L'+str(i),L);add('T'+str(i),Z)
                n=i+11
                l=(n*pi+phases[1][0]-phases[0][1]-2*H)/nu[1]+93*D(2).ln()
                r=(n*pi+phases[1][1]-phases[0][0]+2*H)/nu[0]+93*D(2).ln()
                assert L[0]<=l<=r<=L[1] and L[1]-L[0]<D('2e-14')
                assert Z[0]>0 and Z[0]<=temp(r)<=temp(l)<=Z[1] and Z[1]/Z[0]-1<D('2e-13')
                if prev:
                    ratio,rel=balls(one(block,'RATIO '+str(i-1)))
                    add('ratio'+str(i-1),ratio)
                    assert max(map(abs,rel))<D('4e-15') and prev[0]>Z[1]
                    for x in [prev[0]/Z[1],prev[1]/Z[0],*ratio]:
                        assert max(abs(x/y-1) for y in fac)<D('1e-10')
                    assert ratio[0]<=prev[1]/Z[0] and ratio[1]>=prev[0]/Z[1]
                prev=Z
            for n,lower in [(2,1),(3,3),(4,5),(6,7),(8,11)]:
                s=one(block,'SCAN '+str(n)).split()[2:]
                assert len(s)==lower+1 and all(v[-1]=='-+'[i%2] for i,v in enumerate(s))
                m=[int(v[:-1]) for v in s]
                assert m==sorted(set(m)) and (m[0],m[-1])==(35,241)
                original=(T/'evidence'/(h+'.log')).read_text()
                assert original.count(f'SCAN 1e-{n} ' + ' '.join(s)+f' lower {lower}\n')==4
        print(h,'both precisions passed')
    # All twelve the primary band calculation blocks must contain or overlap our independently generated results.
    for h in hosts:
        old=(T/'evidence'/(h+'.log')).read_text()
        for block in re.findall(r'BITS (?:256|512) FLINT [^\n]*\n(.*?)COMPLETE\n',old,re.S):
            for name,key in [('LOW','KERR_LO'),('HIGH','KERR_HI'),('AREA','AREA_ZERO'),
                             ('PHYSICAL','PHYSICAL_BF'),('GHOST_H2','GHOST_H2')]:
                add(name,balls(one(block,key))[0])
            for i,pair in enumerate(balls(one(block,'GHOST_AT_PHYSICAL'))):
                add('SAME_M'+'ab'[i],pair)
            for key,line in zip(['D30','D250','D230'],re.findall(r'^KERR_D .*',block,re.M)):
                add(key,balls(line)[-1])
            for key,pair in zip(['NU','FACTOR'],balls(one(block,'NU'))):add(key,pair)
            for i in range(1,6):
                z=balls(one(block,'KERR_T '+str(i+13)))
                add('L'+str(i),z[0]);add('T'+str(i),z[1])
                if i>1:add('ratio'+str(i-1),z[2])
    print('Joint overlap of the common observables with the primary band calculation')
if __name__=='__main__':
    print(py('exact.py',here).strip())
    with tempfile.TemporaryDirectory() as d:
        py(here/'coframe.py',d)
        assert sha(Path(d)/'frame.inc')==sha(here/'frame.inc')
    numbers(events)
