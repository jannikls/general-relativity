"""Complex Arb Krawczyk tests for finite truncations only. No claim about tails."""
from verify import require
import sys,json,flint
from flint import acb as C,arb as R,ctx
from calculate import mode
ctx.threads=1
def mul(x,y):
    a,b,c=x;p,q,r=y
    return (a*p,b*p+a*q,c*p+a*r)
def div(x,y):
    a,b,c=x;p,q,r=y
    z=a/p
    return (z,(b-z*q)/p,(c-z*r)/p)
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def angular(w,A,a,l,N):
    # m=l. Orthogonal Jacobi basis, descend to the first diagonal pivot.
    m=l
    diag=[R(2*m)/(j*(j+1)) for j in range(l,l+N)]
    d=[(R((j*j-4)*(j*j-m*m))/(4*j*j-1)).sqrt()/j for j in range(l,l+N)]+[R(0)]
    y={}
    for i in range(N):
        j=l+i
        for k,x,z in [(i,diag[i],diag[i]**2+d[i]**2+d[i+1]**2),
                     (i+1,d[i+1],d[i+1]*(diag[i]+diag[min(i+1,N-1)])),
                     (i+2,0,d[i+1]*d[min(i+2,N)])]:
            if k>=N:continue
            u=-4*a*x;v=-a*a*z
            y[i,k]=(w*(u+v*w)+(j*(j+1)-2-A if k==i else 0),u+2*v*w,C(-1 if k==i else 0))
    for k in range(N-1,0,-1):
        for i in range(max(k-2,0),k):
            q=div(y[i,k],y[k,k])
            for j in range(i,k):y[i,j]=sub(y[i,j],mul(q,y[j,k]))
    return y[0,0]
def radial(w,A,a,m,n):
    b=(1-a*a).sqrt();I=C(0,1)
    # expand coefficients in w once
    c=-a*m/b;d=2/b
    alpha=3-I*(2*w+c+d*w);ap=-I*(2+d)
    B=-2+I*((4*(2+b)+2*d)*w+2*c);Bp=I*(4*(2+b)+2*d)
    b2=16+8*b-a*a+4*d;b1=-2*a*m+2*I*(2+b)+4*c+I*d
    b0=b2*w*w+b1*w+1-A+I*c;db=2*b2*w+b1
    H=-1-I*((6+d)*w+c);Hp=-I*(6+d)
    G=(-8-4*d)*w*w+(2*I-4*c-I*d)*w-1-I*c;Gp=(-16-8*d)*w+2*I-4*c-I*d
    F=(C(),C(),C())
    for k in range(n-1,-1,-1):
        den=sub((b0+k*(B-2*k),db+k*Bp,-1),mul(((k+1)*(alpha+k),(k+1)*ap,0),F))
        if not k:return den
        F=div(((k-1)*(H+k)+G,(k-1)*Hp+Gp,0),den)
def calc(a,l,n,N,w,A):
    y=radial(w,A,a,l,n);z=angular(w,A,a,l,N)
    return [y[0],z[0]],[[y[1],y[2]],[z[1],z[2]]]
def check(s,l,n,N):
    w,A=mode(float(s),l,l)[:2]
    w,A=C(complex(w)),C(complex(A));a=R(s)
    for it in range(7):
        f,D=calc(a,l,n,N,w,A)
        (p,q),(r,t)=D
        det=p*t-q*r
        B=[[t/det,-q/det],[-r/det,p/det]]
        dot=lambda a,x:a[0]*x[0]+a[1]*x[1]
        step=[dot(b,f) for b in B]
        if all(abs(e)<R(2)**(-ctx.prec+112) for e in step):break
        w=(w-step[0]).mid();A=(A-step[1]).mid()
    else:
        raise ArithmeticError("Newton center did not settle")
    # real 4-box, inverse complex Jacobian as a real-linear preconditioner
    radius=R(2)**(-ctx.prec+120);v=R(0,radius);box=C(v,v)
    _,J=calc(a,l,n,N,w+box,A+box)
    err=[[C(i==j)-dot(B[i],[J[0][j],J[1][j]]) for j in range(2)] for i in range(2)]
    # Python max need not order overlapping Arb intervals. Prove all
    # row-step combinations, retaining the original descriptive statistic.
    for row in err:
        bound = sum(abs(u.real)+abs(u.imag) for u in row)
        for e in step:
            require(bound + abs(e)/radius < 1, (s,l,n,bound,e))
    norm=max(sum(abs(u.real)+abs(u.imag) for u in row) for row in err)
    ratio=norm+max(map(abs,step))/radius
    require(ratio<1, (s,l,n,step,norm))
    return w+box,A+box,ratio
def run():
    data=[]
    for s in ['0','.263','.5','.68','.7','.835','.836','.84','.845','.85','.853','.854','.86','.95','.99']:
        for l in [2,3,4]:
            u,v,g=check(s,l,360,18);w,A,h=check(s,l,720,26)
            require(abs(u-w)<R('1e-10'), 'poles.py:76')
            data.append(dict(spin=s,l=l,w=w.str(),A=A.str(),coarse_w=u.str(),coarse_A=v.str(),inclusion=[float(g),float(h)],difference=float(abs(w-u).upper())))
        print(s,flush=True)
    json.dump(dict(bits=ctx.prec,flint=flint.__version__,roots=data),open('poles%d.json'%ctx.prec,'w'),indent=2)
if __name__=='__main__':
    require(sys.argv[1:] in (['256'],['512']), 'precision');ctx.prec=int(sys.argv[1]);run()
