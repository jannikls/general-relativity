"""Enclose P_* and both projections of the leading term, with no background fit."""
from compare import *
import json, contextlib, sys, platform

def bracket(z):
    def pair(t):
        k=10**30
        l=int((t.lower()*k).lower().floor().unique_fmpz())
        u=int((t.upper()*k).upper().ceil().unique_fmpz())
        check(u-l<=2,'leading accuracy',t)
        return l,u
    return list(map(pair,(z.real,z.imag,abs(z),z.arg())))
def enclose():
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=300
    N=620
    values={}
    for mode in [0,1]:
        with contextlib.redirect_stdout(sys.stderr):tr.calc(mode)
        d,D=tr.d,tr.D
        norm=parent_poly(eig(2,C(1),66,1)[0])[2]
        _,v,e=eig(4,C(2),76,mode+1)[mode]
        t=pad(v[mode],e)
        mix=pad(v[0],e)*abs(t)/t/(sum(abs(z)**2 for z in v).sqrt()+R(0,e))
        tail=plus(2048*tr.major(pad(tr.P0,R('.04')))*(R(5)/7)**N)
        for k in [4,5,6,7,8,9,10,11,12,16,20,24,28,32]:
            eps=R(10)**(-k)
            b=(eps*(2-eps)).sqrt()
            def step(p):return tr.P0+b**(-2*I*d)*fixed(p,d)
            p=tr.P0.mid()
            for _ in range(24):p=step(p).mid()
            radius=R('1e-64')
            y=pad(p,radius)
            check(abs(step(y)-p)<radius and abs(y-tr.P0)<R('.0005'),'local Rouche',k)
            src=[pad(z,tail) for z in tr.moment_integral(y,N)]
            coeff=far(d,D,b,y)
            if not mode:values[k]={'k':k,'Pstar':bracket(y)}
            row=values[k]
            for name,z in zip(('dir','mix','total'),src+[sum(src)]):
                v4=coeff*z
                if not mode:
                    row['S_'+name]=bracket(v4)
                    row['Y_'+name]=mix*norm*v4
                else:
                    row['Y_'+name]=bracket(row['Y_'+name]+mix*norm*v4)
            if mode: print(json.dumps(row,sort_keys=True,separators=(',',':')),flush=True)
if __name__=='__main__':enclose()
