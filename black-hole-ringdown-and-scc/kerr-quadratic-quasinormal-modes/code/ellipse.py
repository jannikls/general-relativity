"""Coarse complex neighborhood estimates for the infinite response."""
from pathlib import Path
source=Path('panels.py').read_text().split('def worker')[0]
source=source.replace("check(gap>0,'gap')","check(gap>R('.01') and abs(V)<1000 and abs(T)<100 and abs(H)<500 and cost<5000,'gap')").replace('>cost+gap+abs','>cost+gap+1+abs').replace('if cost<0:return 0','if cost< -1:return 0').replace('if not den>0:',"if not den>R('.00001'):").replace('if (gap*N>cost and','check(abs(r)+e<1000,"growth")\n        if (gap*N>cost+1 and')
exec(source)

from angular import eig
from chain import span
import json
I=C(0,1)
def parent(a,w,E,P):
    b=(1-a*a).sqrt(); W=I*w;F=W*(1+b);s=(-4*b*W).sqrt()
    B=-1-2*P;U=4*P+4*F-2;V=1+2*P+(2-8*P)*F+a*w*(4-a*w)-E;T=2-2*P-4*W;H=8*(P-1)*W
    N=int(1800/float(abs(b*w)))
    X=1/R(N).sqrt();t=span(R(0),X);v=(1+t*t).sqrt()
    f=1+B+B*t*t;A=1+t*t*f;j=-(V+B)*t+f*s-A*s/(v*(1+v));h=-U-1-B+t*j
    D=s.real-X*(abs(h)+12*abs(A));L=s.real-X*abs(s)**2/2
    check(L-12*X>s.real/2 and D>abs(f)*X and 12*(D+L-abs(f)*X)>abs(H*t-j+s*h) and
        2*D>X*(abs(f)+abs(T+H*t*t)+t*t*abs(f)*abs(T+H*t*t)) and s.real>16*X,'tail',N)
    z=1-s*X
    r=z.mid();e=plus(z.rad()+R(12)/N)
    # Backward ratio disks, and nested sum of minimal coefficients divided by current one.
    total=C(1);error=plus(16*N*N*R(N).sqrt()/s.real)
    weight=plus(error+(N+1)**2)
    M=mag
    p,u,o,y,g=map(lambda x:x.mid(),[B,U,V,T,H])
    # Compute residuals retaining correlations of P and W in alpha,beta,gamma.
    P0=P.mid();W0=W.mid();F0=F.mid()
    c0=(a*w).mid();E0=E.mid()
    p=-1-2*P0;u=4*P0+4*F0-2;o=1+2*P0+(2-8*P0)*F0+c0*(4-c0)-E0
    y=2-2*P0-4*W0;g=8*(P0-1)*W0
    dp=M(P-P0);dw=M(W-W0);df=M(b*W-(F0-W0));de=M((a*w-c0)*(4-a*w-c0)-(E-E0))
    for n in range(N-1,0,-1):
        m=M(r)+e
        weight=plus((n+1)**2+m*weight)
        Y=1+r*total
        error=plus(Y.rad()+m*error+e*M(total))
        total=Y.mid()
        alpha=(n+1)*(n+p)
        d=2*n*n-u*n-o-alpha*r
        num=n*n+n*y+g
        v=(num/d).mid()
        dP=4*n+2-8*F-2*(n+1)*r
        dF=4*n+2-8*P0
        da=M(alpha)+2*(n+1)*dp
        gap=abs(d).lower()-M(dP)*dp-M(dF)*(dw+df)-de-da*e
        check(gap>0,'pole',n)
        rem=M(num-v*d)+M(8*W-2*n+v*dP)*dp+M(8*(P0-1)-4*n+v*dF)*dw+M(v)*(M(dF)*df+de+da*e)
        e=plus(rem/gap);r=v
    Y=1+r*total
    err=plus((M(r)+e)*error+e*M(total))
    low=abs(Y).lower()-err
    check(low>R('1e-4') and 1+(M(r)+e)*weight<R('1e30'),'sum',low,err,abs(Y))
    return N,float(low)
def worker(k):
    ctx.prec=120;ctx.threads=1
    row=list(csv.reader(open('line/path0.csv')))[k]
    l,u,a,w,E,p,q,g,r,t,Q,b=readrow(row)
    N,j,J=map(int,row[2:5])
    h=abs(span(R(l)/scale,R(u)/scale)-a).upper()
    h=plus(h*R('1.000001'))
    for stage in range(3):
        if stage:
            r=plus(r*Q*R('1.001')); t=plus(t*b*R('1.001'))
        X,V=setup((a,h,w,E,p,q,g,r,t))
        Q,b=verify(X,V,N,j,J)
    def part(left,right,depth=0):
        s=span(R(left)/scale,R(right)/scale)
        spin=C(s,R(0,'1e-13'))+C(R(0,'1e-13'),0)
        check(abs(spin-a)<h,'disc',k)
        diff=spin-a
        omega=pad(w+p*diff,r*Q);A=pad(E+q*diff,t*b+mag(g)*r*Q)
        beta=(1-spin*spin).sqrt()
        base=(1-a*a).sqrt()
        P=I*(omega+(w-a)/base+((p-1)+(w-a)*(spin+a)/(base*(base+beta)))*diff/beta+pad(C(0),r*Q)/beta)
        try:
            check(abs(omega)>R('.3') and abs(omega)<1 and abs(P)<5 and abs(A)<6 and abs(beta)>R('.04'),'regular')
            check(beta.real>R('.04') and abs(beta.imag)<R('.0001') and abs(spin.imag)<R('1e-10') and abs(spin)<1,'kernel')
            # Uniform analytic angular normalization, including reflected complex spin.
            c=spin*omega
            pa=eig(2,c,36,1)[0]
            check((pa[0]-A).contains(0),'parent eigenvalue')
            K=16
            modes=eig(4,2*c,32,K)
            for i,(ev,v,e) in enumerate([pa]+modes):
                h0=sum(abs(z)**2 for z in v).sqrt()
                check(h0<2 and e<R('.12') and abs(v[max(0,i-1)])>R('.6') and abs(sum(z*z for z in v))>R('.65') and abs(ev)<500,'phase')
            cut=[radial(spin,omega,ev) for ev,_,_ in modes]
            radial(spin,omega,C(0),K)
            U=Mat([v[:K] for _,v,e in modes]).inv()
            norm=(max(sum(mag(z) for z in row) for row in U.tolist())*max(sum(mag(z) for z in row) for row in U.transpose().tolist())).sqrt()
            off=sum(mag(z)**2 for _,v,e in modes for z in v[K:]).sqrt()
            check(norm*(sum(e**2 for _,v,e in modes).sqrt()+off)<R('.5'),'angular complement')
            n,low=parent(spin,omega,A,P)
            return [[k,left,right,n,low,max(cut)]]
        except ArithmeticError as ex:
            if depth==0:print(k,str(ex)[:160],file=sys.stderr,flush=True)
            if depth>=9:raise ArithmeticError(k,left,right,ex)
            m=(left+right)//2
            return part(left,m,depth+1)+part(m,right,depth+1)
    return part(l,u)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    first,last=map(int,sys.argv[1].split('-'))
    with ProcessPoolExecutor(1) as pool:
        for rows in pool.map(worker,range(first,last)):
            for item in rows:print(json.dumps(item),flush=True)
