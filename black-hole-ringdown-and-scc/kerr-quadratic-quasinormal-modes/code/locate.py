"""Approximate centers only. No output of the locator is trusted."""
from angular import *
import csv, subprocess
def seed(a):
    rows=list(csv.DictReader(open('base/samples.csv')))
    a=float(a)
    if a<0: return C(.37367+.12*a,-.089)
    if a>.99999:
        b=(1-a*a)**.5
        return C(1-1.02546*b,-.25*b)
    r=min(rows,key=lambda t:abs(float(t['spin'])-a))
    return C(r['w_re'],r['w_im'])
def locate(a,digits):
    a=R(a)
    b=(1-a*a).sqrt()
    def f(w,level):
        E=guess(2,a*w,level)
        W=C(0,1)*w
        P=((1+b)*W-C(0,a))/b
        B=-1-2*P; U=4*P+4*W*(1+b)-2
        V=-8*P*W*(1+b)+2*P+2*W*(1+b)+1-(a*w)**2+4*a*w-E
        T=-2*P-4*W+2
        H=8*P*W-8*W
        D=int((1.08*level**2+60)/float(b*abs(w)))
        v=1-(-4*b*W/D).sqrt()
        for n in range(D,0,-1):
            v=((n*n+n*T+H)/(2*n*n-n*U-V-(n+1)*(n+B)*v)).mid()
        return (V+B*v).mid()
    w=seed(a)
    for lev,d in [(12,15),(30,40),(62,digits)]:
        old=w+C('1e-10','1e-10')
        z=f(old,lev)
        for _ in range(14):
            y=f(w,lev)
            if abs(y)<R(10)**(-d):break
            old,z,w=w,y,(w-y*(w-old)/(y-z)).mid()
        else: raise ArithmeticError('locator',w,y)
    return w
