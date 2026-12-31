"""Generate decimal proposals. Never imported by verification."""
from chain import *
import propose as pr, csv, traceback, math
def fmt(x):return [str(x.real),str(x.imag)]
def build(n):
    w,A,p,q,g=pr.root(pr.seeds[n],4,0,n)
    l=0; a=0; last=None; count=0; step=scale//90
    with open('path%d.csv'%n,'w') as f:
        out=csv.writer(f)
        while l<end:
            step=min(step,int((scale-l)*.07),end-l)
            if n in [5,6] and 8100000000<l<9550000000:
                x=abs(l-8969300000)
                step=min(step,300000+int(x*.085))
                if l<8976673000 and l+step>8976673000:step=8976673000-l
                if l==8976673000:step=1000
                if l==8976674000:step=300000
            u=l+step
            if end-u<step//3:u=end
            b=(l+u)/(2*scale)
            h=(u-l)/(2*scale)
            try:
                W,H,P,Q,G=pr.root(w+p*(b-a),A+q*(b-a),b,n)
                c=pr.cm.sqrt(-4j*W*pr.cm.sqrt(1-b*b)).real
                r=h*(.25+abs(P))
                if n==5 and b>.87:r=h*(1.8+.11/(1-b)+abs(P))
                t=max(r,abs(Q)*h*.6)
                N=max(520,int(80/c),int(95/(1-b)**.5) if n==5 else int(90/(1-b)**.35))
                J=min(N,int(32+4/c**2+(18/c if c>.14 else 100)))
                if n==5 and b>.95:J=min(N,int(75/c))
                if c<.17:J=N
                row=[str(x) for x in [l,u,N,n,J]]+sum(map(fmt,[W,H,P,Q,G]),[])+[str(r),str(t)]
                B=readrow(row)
                assert B[10]<R('.68') and B[11]<R('.68')
                if last:glue(last,B)
            except (AssertionError,ValueError,ZeroDivisionError) as e:
                if step<100:print('STOP',n,l,step,traceback.format_exc(),row,flush=True);raise
                step=int(step*.58)
                continue
            out.writerow(row);f.flush()
            count+=1
            if count%40==0:print(n,count,u,step,N,J,flush=True)
            last=B
            w,A,p,q,g=W,H,P,Q,G
            a=b;l=u
            step=int(step*(1.23 if B[10]<R('.21') else 1.03 if B[10]<R('.48') else .95))
    print('done',n,count,flush=True)
if __name__=='__main__':build(int(sys.argv[1]))
