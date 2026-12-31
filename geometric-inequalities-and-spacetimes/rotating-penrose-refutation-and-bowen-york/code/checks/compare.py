from integrity import T
from fractions import Fraction as Q
import re
from pathlib import Path
def balls(s):
    return {f:(Q(x)-Q(r),Q(x)+Q(r)) for f,x,r in re.findall(r'([\w]+)[ =]\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',s)}
def intersect(v):
    assert max(a for a,b in v)<=min(b for a,b in v)
def getruns():
    runs=[]
    for base in [T/'data',T/'previous']:
        for h in ('arm','x86a','x86b'):
            s=(base/(h+'.log')).read_text()
            assert s.count('Scratch removed')==1
            r=s.split('FLINT ')[1:];assert len(r)==2
            for b,u in zip([256,512],r):
                assert u.count('\nPASS\n')==1 and ('prec='+str(b)) in u.splitlines()[0]
                res={}
                for line in u.splitlines():
                    if line.startswith(('J=','extreme ','local ','rt','wave ','orbital ')):
                        key=line.split()[0].replace('J=','j')
                        if key in ['wave','orbital']:key+=line.split()[1].split('=')[1]
                        for f,ab in balls(line).items():
                            assert (key,f) not in res
                            res[key,f]=ab
                assert len(res)==198
                print(base.name,h,b,len(res))
                runs.append(res)
    for k in runs[0]:intersect([r[k] for r in runs])
    print('All 198 quantities have common intersections, 12 runs')
    return runs
def fresh():
    d={}
    for line in Path('logs/finite.log').read_text().splitlines():
        d[line.split()[0]]=balls(line)
    assert len(d)==29
    return d
if __name__=='__main__':
    runs=getruns()
    d=fresh();n=0
    for name,row in d.items():
        for f in ('M','R2','RP') if name.startswith('wave') else ('M','R2','RP','C'):
            intersect([row[f]]+[r[name,f] for r in runs])
            n+=1
    print(n,'fresh finite and wave observables intersect all 12 C++ runs')
    assert d['wave2']['RP'][0]>d['wave1']['RP'][1]>d['wave1']['RP'][0]>d['j1']['RP'][1]
    assert d['j286.51970']['C'][1]<d['j300']['C'][0]<d['j300']['C'][1]<Q('.83894165')
    print('wave ordering and finite comparison PASS')
