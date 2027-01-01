"""Independent angular index test using the infinite angular operator."""
from wind import *
def read(k):return json.load(open(k+str(ctx.prec)+'.json'))['results']
def pair(s):
    if ' + ' in s:
        x,y=s.split(' + ')
        return C(R(x),R(y[:-1]))
    raise ValueError(s)
def gap(s,m,c,rad,n):
    z,b,err,M,t=hull(c,rad,s,m,n)
    widths=[err[i]+abs(b[i])*rad+sum(M[i]) for i in range(n)]
    lo=min([(z[i].real-widths[i]).lower() for i in range(1,n)]+[(t-sum(M[-1])).lower()])
    hi=(z[0].real+widths[0]).upper()
    return hi,lo
ctx.prec=int(sys.argv[1])
rows=[]
for rec in read('mode'):
    w=pair(rec['omega']);E=pair(rec['E'])
    m=rec['m'];c=R(rec['a'])*w
    # axisymmetric labels use established simple ordering. For m=1
    # trace the isolated lowest spectral group continuously from zero.
    num=1 if m==0 else 32
    low=[]
    for j in range(num):
        if m==0:
            z=complex(c);r=up(abs(c-C(z)))
        else:
            z=complex(c*(2*j+1)/(2*num))
            r=up(abs(c*(2*j+1)/(2*num)-C(z))+abs(c)/(2*num))
        hi,lo=gap(2,m,z,r,32 if m==0 else 13)
        assert hi<lo,(c,j,hi,lo)
        low.append(float(lo-hi))
    assert E.real<lo
    rows.append(dict(case=rec['case'],l=2,margin=min(low)))
for rec in read('edge'):
    w=pair(rec['omega']);E=pair(rec['E'])
    assert abs(R(rec['a'])*w-1)<R('.003')
    hi,lo=gap(2,2,1+0j,.0031,14)
    assert hi<lo and E.real<lo
    rows.append(dict(case=rec['case'],l=2,margin=float(lo-hi)))
print(rows)
emit('labels'+sys.argv[1],rows)
