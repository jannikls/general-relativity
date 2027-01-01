from modes import *
from math import factorial as fac

def point(s,l,m,N,h):
    v=N+h
    e=m/(v*v-m*m).sqrt()
    a=v*e/m
    w0=e*h/2
    g=R(16)**l/R.pi()*e**(2*l+2)*w0**(2*l+1)*(R(fac(l-s)*fac(l+s))/(fac(2*l)*fac(2*l+1)))**2*fac(N+l)/fac(N-l-1)
    w=C(w0,g)
    E=l*(l+1)-2*a*w*m*s*s/(l*(l+1))
    row=include(s,m,a,w,E,'birth %d %d %d %d '%(s,l,m,N)+str(h),110 if ctx.prec==256 else 160)
    parts=row['omega'].split(' + ') if ' + ' in row['omega'] else row['omega'].split(' - ')
    x=R(parts[0])
    y=R(parts[1][:-1])*(1 if ' + ' in row['omega'] else -1)
    assert x/w0>0 and y/g>0
    row.update(l=l,N=N,delta=str(h),real_ratio=str(x/w0),growth_ratio=str(y/g))
    print('comparison',float(x/w0),float(y/g),flush=True)
    return row

ctx.prec=int(sys.argv[1])
rows=[]
for case in sys.argv[2:]:
    s,l,m,N=map(int,case)
    for j in (1,-1):
        rows.append(point(s,l,m,N,R(j)/100))
    emit('post'+sys.argv[1],rows)
