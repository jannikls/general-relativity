"""Destructive tests on copies in memory, separate from Lean mutants."""
from verify import *
ctx.prec=256
D,d=load(256)
modes=check_direct(D)
g=groups(d,deck.spans()[-1])
def reject(name,func,*args):
    try:func(*args)
    except AssertionError:print('REJECTED',name)
    else:raise RuntimeError('accepted '+name)
for tag,m,l in [('pole',2,2),('axis',0,5),('last',720,720),('offset',360,361)]:
    r=next(k for k in D if k[:2]==(m,l))
    tmp=D.copy()
    v=tmp.pop(r)
    reject('missing '+tag,check_direct,tmp)
    tmp[r[:2]+(r[2]+1,)+r[3:]]=v
    reject('band gap '+tag,check_direct,tmp)
for name,key in [('infinite',next(r for r in g if not r[1])),('sectoral',next(r for r in g if r[0]==721 and r[2]==0)),('terminal',next(r for r in g if r[0]==8))]:
    tmp=g.copy();v=tmp.pop(key)
    reject(name+' removed',partition,modes,tmp)
    tmp[key[:6]+(1,)+key[7:]]=v
    reject(name+' exterior gap',partition,modes,tmp)
r=next(r for r in g if r[0]==721 and r[2]==0)
tmp=g.copy();v=tmp.pop(r);tmp[(720,)+r[1:]]=v
reject('overlap',partition,modes,tmp)
r=next(r for r in g if not r[1])
tmp=g.copy();tmp[r]=[g[r][0],'0',*g[r][2:]]
reject('nondecaying central tail',partition,modes,tmp)
print('PASS 16 numerical rejection tests')
