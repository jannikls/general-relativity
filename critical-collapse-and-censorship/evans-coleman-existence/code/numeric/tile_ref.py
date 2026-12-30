"""A second high-frequency solve. Regenerate matrices from the background.
Use the mesh and upper growth bounds as proposals, never the original samples as data for a solve."""
import json,sys,subprocess
from fractions import Fraction
from pathlib import Path
from validation import prep,R,C,P,W,order,ctx,widen,Mat
from radial import system
from flint import acb_mat
I=Mat([[1,0,0],[0,1,0],[0,0,1]])
c=C('4.5','662.12');rho=R('10.73')
def export(data,ip,j,m,N,k,p,b):
    order(N)
    x,h,end,a,n,*_=data[ip]
    shift=P([end*j/m,end/m])
    a,n=[widen(y(shift),R('3e-78')) for y in [a,n]]
    u=W(P([0,h*end/m]));t=x+h*shift[0]+u
    kind='center' if ip==j==0 else 'sound' if ip==12 and not j else 'step'
    L,H=[system('mono',ip,t,u,a,n,kind,s) for s in (0,1)]
    pairs=[[(v,w-v) for v,w in zip(r,q)] for r,q in zip(L,H)]
    def lift(fn):
        if ip<12:return Mat([[fn(*y) for y in r] for r in pairs])
        def val(i,j):
            if i!=j:return fn(*pairs[j][i])
            return fn(*[sum(pairs[q][q][m] for q in range(3) if q!=j) for m in range(2)])
        return Mat([[val(i,j) for j in range(3)] for i in range(3)])
    # Full-circle bounds, comparing the absolute residual in the tail to the
    # positive inverse. Only a fixed scalar bound for each step goes to C++.
    def entry(a,b,j,r):return abs(a.p[j]+c*b.p[j])+r*abs(b.p[j])
    T=lift(lambda a,b:entry(a,b,0,rho))
    G=lift(lambda a,b:sum(entry(a,b,h,rho) for h in range(1,N+1))+a.e+(abs(c)+rho)*b.e)
    ell=R(N+1)
    Q=I
    if kind=='center':
        d=R(3)/2
        Q+=T/(ell+d)+T*(T+d*I)/((ell+d)*575)
    if kind=='sound':Q+=T/575
    Q=Q/ell
    assert (c.imag-2*rho)*R('.9098')>575
    M=Q*G
    w=(I-M).solve(Mat([[1],[1],[1]]))
    assert min(v.lower() for v in w.entries())>0
    slope=max((v/u).upper() for v,u in zip((M*w).entries(),w.entries()))
    assert slope<1
    K=(max(v.upper() for v in w.entries())*max((sum(row)/v).upper() for row,v in zip(Q.tolist(),w.entries()))/(1-slope)).upper()
    if kind=='step':
        # Uniform bound on the ordinary radial generator on the larger spectral disk.
        # Removing the common radial factor shifts all positive powers down one.
        rad=rho*2**p
        B=lift(lambda a,b:sum(entry(a,b,h,rad) for h in range(1,N+1))+(a.e+(abs(c)+rad)*b.e))
        v=Mat([[1],[1],[1]]);best=R(10)**1000
        for it in range(14):
            z=B*v
            rate=max((y/r).upper() for y,r in zip(z.entries(),v.entries()))
            cost=rate.exp()*max(v.entries())/min(v.entries())
            best=min(best,cost.upper())
            v=Mat([[(f+y/rate).upper()] for f,y in zip(v.entries(),z.entries())])
        while not best<R(2)**b:b+=1
        assert b<300
    else:
        assert (ip,k,p,b) in [(0,392,1,184),(12,264,1,56)]
        # Majorize the exterior and centre starts by a uniform bound for all
        # shifted inverses on twice the disk, distinct from the original tape.
        rad=rho*2
        T=lift(lambda a,b:entry(a,b,0,rad))
        Z=[lift(lambda a,b:entry(a,b,h,rad)) for h in range(N+1)]
        Z[0]=lift(lambda a,b:a.e+(abs(c)+rad)*b.e)
        v=Mat([[1],[3],[2*(abs(c)+rad)]]) if ip==0 else Mat([[entry(a,b,0,rad)] for a,b in pairs[1]])
        y=[v];total=v
        for m0 in range(1,N+1):
            t=Z[m0]*v
            for m1 in range(1,m0):t+=Z[m0-m1]*y[m1]
            Q=(I+T/575) if ip else (I+T/(m0+d)+T*(T+d*I)/((m0+d)*575))
            t=Q*t/m0
            y.append(t);total+=t
        M=(Q*sum(Z[1:],Z[0]))/(N+1)
        w=(I-M).solve(Mat([[1],[1],[1]]))
        assert min(w.entries())>0
        rate=max((v/u).upper() for v,u in zip((M*w).entries(),w.entries()))
        assert rate<1
        best=max(total.entries())*max(w.entries())/(min(w.entries())*(1-rate))
        while not best<R(2)**b:b+=1
        assert b<500
    k=max(k+8,8*((b+225+8*p-1)//(8*p)))
    assert b+2-k*p<=-223
    with open('local.in','w') as f:
        print(N,ip,kind,k,K.str(30),file=f)
        for row in pairs:
            for a,b1 in row:
                for v in (a,b1,W(0)):
                    print(v.e.str(35),file=f)
                    for i in range(N+1):print(v.p[i].str(87),file=f)
    return k,b+2-k*p

def inflate(row,alias,doubled):
    # Bound the Euclidean norms at the nodes. Pay each input once through the
    # inverse transform, and charge all Fourier deviations again before extension.
    k=len(row)
    q=C.dft([x.mid() for x in row])
    err=alias+sum(x.rad() for x in row)+sum(x.rad() for x in q)/k
    # The deviation of a single true coefficient from the midpoint DFT
    # divided by k is at most err. At radius 2 charge the remaining powers
    # beyond the local FFT using M*(2/2^p)^k/(1-2/2^p) for p >= 2.
    if doubled is not None:
        high=alias
        for w in reversed(q):high=2*high+abs(w.mid())/k+err
        # The Horner loop has amplified our initial high charge by 2^k.
        # This pays the complete analytic tail.
        doubled.append(high.upper())
    pad=[x.mid()/k for x in q]+[C(0)]*(2560-k)
    e=C(R(0,err),R(0,err))
    o=C.dft(pad)
    return [o[-j]+e for j in range(2560)]
def combine(blocks):
    if len(blocks)==1:return blocks[0]
    h=len(blocks)//2
    return [v*w for v,w in zip(combine(blocks[h:]),combine(blocks[:h]))]
def main():
    global c,rho
    data,_=prep()
    c=C('4.5','662.12');rho=R('10.73')
    plan=json.load(open('schedule'))
    mode=sys.argv[1]
    sub=mode=='test'
    picked={0,6,36,76,112,118,144,165,174}
    def read(raw):
        return [C(*[R(x) for x in part.split(';')]) for part in raw.strip().split('|')]
    assert len(plan)==175
    pos=Fraction(0)
    stacks={i:[] for i in (256,512)}
    first={};total=0
    bounds={bits:R(3)*(4*rho).exp() for bits in (256,512)}
    for i,(ip,j,m,N,k,p,b) in enumerate(plan):
        assert Fraction(ip)+Fraction(j,m)==pos
        pos+=Fraction(1,m)
        if sub and i not in picked:continue
        ctx.prec=512
        k,e=export(data,ip,j,m,N,k,p,b)
        if mode=='prepare':
            print('PREP',i,N,k,e)
            continue
        total+=k
        for bits in (256,512):
            ctx.prec=bits
            workers=[subprocess.Popen(['./substep',str(bits),str(jj)]) for jj in (0,1)]
            codes=[w.wait() for w in workers]
            assert codes==[0,0]
            rows=[read(line) for jj in (0,1) for line in Path('local'+str(jj)).read_text().splitlines()]
            assert len(rows)==k
            err=max(v.rad().upper() for row in rows for v in row)
            print('local',bits,i,ip,j,m,N,k,e,err.str(6))
            if sub:continue
            larger=[] if p>1 else None
            entries=[inflate(t,R(2)**e,larger) for t in zip(*rows)]
            if larger is None:bounds[bits]*=R(2)**(e+k-2)
            else:
                assert len(larger)==9
                bounds[bits]*=max(sum(larger[j:j+3]).upper() for j in (0,3,6))
            mat=[acb_mat(3,len(entries)//3,list(t)) for t in zip(*entries)]
            stack=stacks[bits]
            if ip==12 and j==0:
                first[bits]=combine([r for h,r in stack]);stack.clear()
            size=1
            while stack and stack[-1][0]==size:
                prev=stack.pop()[1]
                mat=[a*b for a,b in zip(mat,prev)]
                size*=2
            stack.append((size,mat))
    assert pos==17
    if sub or mode=="prepare":return
    for bits,stack in stacks.items():
        ctx.prec=bits
        second=combine([r for h,r in stack])
        old=list(map(lambda s:read(s)[0],Path('points').read_text().splitlines()))
        new=[(u.transpose()*v)[0,0]*(-2*rho*(C(2*j)/2560).exp_pi_i()).exp() for j,(u,v) in enumerate(zip(first[bits],second))]
        assert len(new)==len(old)==2560
        err=max(v.rad().upper() for v in new)
        print('new raw radius',bits,err.str(12),'local solves',total)
        print('new outer log2',bits,(bounds[bits].log()/R(2).log()).str(10))
        assert bounds[bits]<R(2)**1163
        assert err<R('1.24e-24') and all(v.overlaps(w) for v,w in zip(new,old))
        with open('alternate'+str(bits),'w') as f:
            for z in new:print(z.real.str(86),z.imag.str(86),sep=';',file=f)
        print('PASS second tile',bits)
if __name__=='__main__':main()
