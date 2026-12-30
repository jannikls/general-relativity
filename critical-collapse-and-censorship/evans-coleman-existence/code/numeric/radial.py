"""Fresh radial equations in a real Taylor algebra, exported to a different
convolution solver. No imports from either source package."""
import validation as r
from validation import R,C,P,W,ctx,ln,cleared,widen,order,prep,pad
from pathlib import Path
import subprocess as sp,sys
def system(mode,i,t,u,a,n,at,s):
    # Return direct rows, including the factor converting the Euler coordinate.
    d=1-a;H=(3+a)/(3*d);m=t*n-(3+a)/2;l=ln(a,n,t)
    h=3*d*((3+a)/2-(t-1)*n)/4
    Z=1+t*(2*h*H-a*a)/3
    F=(1 if at=='center' else u/t)/(2*l)
    q=R(1)/3
    if mode=='odd':
        k=s-1;A=l/d;D=(1-q*t)*A/2
        y=l*F
        b=-3/(t*A) if at=='light' else y/D
        V=(6*Z+t*h*(2-18*H)/9)/(2*l*d)
        return [[-3*y,b],[y*(V+t*k/6+t*(k*k)/(6*A)),b*t*k/3-2*y]]
    G=-1/(2*l*t) if at=='sound' else F/(1-t)
    B=s*d
    if mode=='mono':
        def col(Y,b,v):
            y=v-(B+a)*Y-a*b/3
            w=y+3*Y+b
            p=m*(w-2*q*b-2*Y)-B*b-2*(v-a*Y-a*b/3)
            z=n*(w+2*q*b+2*Y)-a*v+h*((H-q)*Y+(H-1)*b/3)
            db=G*(3*w+t*(z-B*v-p))
            return [F*y,db,F*(p-(l+a*t*n/3)*v)-db]
        return list(zip(col(1,0,0),col(0,1,0),col(0,0,1)))
    ell=1 if mode=='dip' else 2
    J=ell*(ell+1)
    A,U=cleared(a,n,t)
    A=A/6
    U=U/12
    if at=='sound':
        # The compatible constant is exactly zero in (t-1) Dn.
        assert U.p[0].contains(0)
        dn=W(U.p.right_shift(1)+P([0]*r.N+[R(0,U.e)]),U.e)/u.p[1]
    else:dn=U/(t-1)
    dN=t*(2*l*n+dn)
    w=a*t*n/3-1;v=l+a*(t*n/3-1)
    ang=(l+w)*m-A/2-a*(t*n/3-1)*t*n/3+2*dN/3
    T=-3/(2*l*t) if at=='light' else F/(1-t/3)
    def col(k,b,c,e,p):
        # Eliminate S P first, retain the two distinct characteristic divisors.
        y=k+t*c/3
        Rk=b+B*k;Rc=e+B*c
        dp=-(2*n*y+e+(B+2*m)*p)
        ak=(2*B+v)*b+(B*(B+v)-s*A)*k
        ac=(2*B+v)*e+(B*(B+v)-s*A)*c
        w2=2*h*H-a*a
        sk=4*t*t*a*Rc/9+t*(14*a+m)*Rk/3-2*t*e/3-(t*n+2)*b
        sk+=y*(J*Z-2*t*w2+2*t*a*(2*m+a)/3-4*t*h/3)-2*(J-2)*t*Z*c/3
        sk+=t*p*(8*a*(1+t*n/3)-4*m)/3
        sc=-4*y*(t*n*n/3+h-3*h*H-a*(m-a))+(J-2)*Z*c+t*m*Rc
        sc+=4*(m-a)*Rk+(2-5*t*n/3)*e-2*p*(2*t*m*n/3-2*(m-a)+ang)
        eb=G*(sk+t*ak-w*b+2*t*a*dp/3)
        ee=T*(sc+t*ac/3-w*e-2*(m-a)*dp)
        return [v-F*((s+degree)*l-s)*var for v,degree,var in zip((F*b,eb,F*e,ee,F*dp),
                       (ell,ell,ell+2,ell+2,ell+1),(k,b,c,e,p))]
    return list(zip(*[col(*[int(j==k) for j in range(5)]) for k in range(5)]))
def pieces(data,mode):
    odd=mode=='odd'
    ids=([*range(12),*range(16,11,-1)] if odd else list(range(17)))
    if mode in ('odd','quad'):ids.extend([*range(17,24),27,26,25,24])
    for i in ids:
        x,h,end,a,n,*_=data[i]
        rev=i>=24 or (odd and 12<=i<=16)
        u0=(3-x)/h if i==27 else end if rev else R(0)
        u1=R(0) if rev else end
        a0='center' if i==0 else 'sound' if i in (12,17) and not odd else 'light' if i==27 else 'step'
        if odd:count=5 if i in (0,27) else 4
        else:count={0:1,12:1,17:1,27:1,26:7,25:3}.get(i,2)
        for k in range(count):
            # After a singular start, the next radius must be strictly smaller
            # than the distance back to the singularity.
            if odd and i in (0,27):
                cuts=[0,4,6,8,12,16]
                v=u0+(u1-u0)*cuts[k]/16
                du=(u1-u0)*(cuts[k+1]-cuts[k])/16
            else:
                du=(u1-u0)/count; v=u0+du*k
            assert abs(v)+abs(du)<R('1.00000001')
            b=[widen(f(P([v,du])),R('1e-70')) for f in (a,n)]
            u=W(P([0,h*du]));t=x+h*v+u
            kind=a0 if k==0 else 'step'
            A,B,C1=[system(mode,i,t,u,*b,kind,s) for s in (0,1,-1)]
            yield i,kind,[[[y,(p-m)/2,(p+m)/2-y] for y,p,m in zip(*row)] for row in zip(A,B,C1)]
def export(data,mode,n):
    order(n)
    with open(mode+'.coeff','w') as f:
        for i,k,mat in pieces(data,mode):
            print(i,k,file=f)
            for row in mat:
                for a in row:
                    for w in a:
                        print(w.e.str(39),file=f)
                        for j in range(n+1):print(w.p[j].str(57),file=f)
        print(-1,'end',file=f)
    print('coefficient export',mode,n)
if __name__=='__main__':
    data,_=prep()
    for mode,n in [('mono',159),('dip',104),('odd',163),('quad',80)]:
        ctx.prec=512
        export(data,mode,n)
        for bits in (256,512):
            sp.run(['./modes',mode,str(n),str(bits)],check=True)
