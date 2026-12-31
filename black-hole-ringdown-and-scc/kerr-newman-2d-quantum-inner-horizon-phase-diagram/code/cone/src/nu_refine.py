"""Vary wave integrator step, matching radius and frequency tail of coupled nu.cpp.
Use rotational degeneracy on the nonspinning axis."""
from pathlib import Path
import math,subprocess,concurrent.futures as cf,re

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

src=Path('nu.cpp').read_text()
def build(name,scale,cut,y):
    s=src
    for old,new in [('(R)0.06L*y',f'(R){.06*scale}L*y'),('(R)0.12L/',f'(R){.12*scale}L/'),('45/w',f'{y}/w'),
                    ('4.0L,6.5L','4.0L,6.5L'+cut),('tm<=tj;tm+=2','tm<=(a==0?-tj:tj);tm+=2'),
                    ('T+=Tj;', 'if(a==0)Tj*=tj+1;T+=Tj;'),('sqrtl(lam2(tj,tm,w))','(a==0?(tj+1)*0.5L:sqrtl(lam2(tj,tm,w)))')]:
        require(old in s)
        s=s.replace(old,new)
    subprocess.run(['g++','-O3','-std=c++17','-x','c++','-','-o',name],input=s,text=True,check=True)
def calc(name,d,a,tj,ng):
    line=subprocess.check_output(['./'+name,'t',str(d),str(a),str(tj),str(ng)],text=True)
    return float(re.search(' C=([^ ]+)',line)[1])
def axis(p):
    name,q,tj,ng=p
    return (p,calc(name,math.sqrt(1-q*q),0,tj,ng))
def find(params):
    name,d,l,r,j,ng=params
    def fun(t):
        return calc(name,d,t,j,ng) if d else calc(name,math.sqrt(1-t*t),0,j,ng)
    f,g=fun(l),fun(r)
    if f*g>=0:return params,'no bracket',f,g
    for _ in range(10):
        u=(l+r)/2
        v=fun(u)
        if f*v>0:l,f=u,v
        else:r,g=u,v
    b=(l+r)/2
    return params,'crossing',l,r,f,g,'lambda',b/math.sqrt(1+b*b) if d else None
if __name__=='__main__':
    build('base',1,'',45)
    build('fine',.5,',8.5L',60)
    build('finer',.25,',8.5L,10.5L',75)
    with cf.ThreadPoolExecutor(4) as pool:
        for x in pool.map(axis,[(exe,q,tj,n) for exe in ['base','fine','finer'] for q in [.8,.9,.982,.98238,.983] for tj,n in [(7,14),(11,18)]]):
            print(x,flush=True)
        for x in pool.map(find,[(exe,0,.982,.983,9,16) for exe in ['base','fine','finer']]+[('fine',d,l,r,j,12) for d,l,r,j in [(.0001,1.7382,1.7388,3),(.01,1.84,1.86,5),(.02,1.93,2,5),(.05,2.32,2.42,7),(.1,2.24,2.35,9)]]):
            print(x,flush=True)
