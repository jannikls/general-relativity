if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Generate exact radial forcing for the fourth-order Green quadratures."""
from charges import *
def sources():
    hs,q=read('A')
    F=ein(hs,4,om2=q)[0][4]
    proj=project(F)
    # F_zz w + F_PP /w is the angular difference. Basis w P_l''.
    for (f,m),u in harmonics(w*F[2,2]+iw*F[3,3]).items():
        while u:
            l=int(u.a.degrees()[3])
            coef=L(sum((C**b*S**i*X**k*v for (b,i,k,d,_,_),v in u.a.terms() if d==l),R.constant(0))/Y(l,2).leading_coefficient(),u.i)
            u-=coef*Y(l,2)
            proj[l,m,f,'p'].append(coef)
    data={}
    for (l,m,f,p),u in sorted(proj.items()):
        assert not m and p=='p'
        if f<0:continue
        if len(u)==8:u.append(zero)
        g=[(u[1]-u[0])*Q(1,2)-u[2],(u[0]-u[1])*Q(1,2)-u[2],u[3],u[4],u[6],u[8]]
        data[f'{l},{3*f}']=[[[int(b),int(i),int(h),str(v)] for (b,i,h,_,_,_),v in a.terms().items()] for a in g]
    return data
if __name__=='__main__':
    data=sources()
    print('fourth-order forcing',sorted(data))
    with open('fourth.json','w') as f:json.dump(data,f,separators=(',',':'))
