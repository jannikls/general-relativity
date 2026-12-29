if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Solvability, mass comparison, and transverse generator in boundary time."""
__author__ = "Jannik Schilling"
from geon_o4_bg import *
def mass(H,n):
    # Extract the c^3 coefficient of the conformal radial monopole, divided by 2 pi.
    f=decompose(H[n,0,0],0,10)['P',0][1].compact()
    t=sp.Symbol("t")
    z=sp.acos(t)/sp.sqrt(1-t*t)
    poly=sum(sp.Rational(str(b))*t**int(i+f.b+2)*z**int(j)*sp.pi**(2*int(p))
           for (i,u,j,p),b in f.p.terms() if i+f.b+2<=3)
    expr=poly*(1-t*t)**sp.Rational(f.a,2)
    val=sp.expand(sp.series(expr,t,0,4).removeO().coeff(t,3)/(2*sp.pi))
    return Q(str(val.coeff(sp.pi,0)))*one+Q(str(val.coeff(sp.pi,2)))*P

def evaluate(root):
    H,B=generate(root)
    vals=[]
    for r in range(3):
        a,=shell(1,r)
        N=norm(a)
        check(N==(54 if r else Q(9,4)),'kinetic norm')
        # Remove the time corrections and recover the cubic obstruction.
        unshifted=calc(H,B,(3,1,r),shift=0,b=0)[0]
        cubic=scalar(project(a,unshifted))/N
        check(cubic==nu+(shear if r==2 else 0),'cubic sign',r)
        vals.append(project5(H,B,1,r)[a])
        for k in (3,5):
            out=project5(H,B,k,r)
            check(not any(out.values()),'fifth-order obstruction',k,r,out)
            print('column',r,'frequency',3*k,'zeros',len(out))
    w,x,y=vals
    c4=w-x
    b4=y-w
    check(nu/4==Q(-3663,8960),'standing cosine')
    M2=mass(H,2)
    M4=mass(H,4)
    check(M2==Q(27,32),'mass')
    check(w==3*(-Q(407,630)*M4+(1476864425925*P-14604436416496)/84756672000*M2*M2),'FF 63')
    diff=16*(4760806742295-4588209459927)*one-6615*(1172738247-1116206877)*P
    check(c4==Q(3,2)*Q(256,25)*diff/(1836843008*1792),'FF 28-29')
    coeffs={'mass2/pi':M2,'mass4/pi':M4,'omega2':nu*one,'omega4':w,'X':x,'Y':y,
            'b':shear*one,'a4':0*one,'b4':b4,'c4':c4,'d4':0*one,'b*c4':shear*c4}
    with (root/'coefficients.tsv').open('w') as out:
        print('name','constant','pi^2',sep='\t',file=out)
        for label,f in coeffs.items():
            a=f[(0,0,0,0)]
            b=f[(0,0,0,1)]
            check(f==a*one+b*P,'degree',label)
            print(label,a,b,sep='\t',file=out)
    print('M/π',M2,M4,'omega4',w)
    print('b4',b4,'c4',c4,'lambda^2 / eps^6',shear*c4)
    print('PASS Dias–Santos Table I, Fodor–Forgács (28), (29), (63)')
if __name__=='__main__':evaluate(Path('.'))
