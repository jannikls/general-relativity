"""Independent outer estimate on the cleared radius-16 circle, then a new 432-node test."""
import subprocess as sp
from pathlib import Path
import validation as r
from radial import export,pieces
from validation import R,Mat,ctx,pad
def majorant(data,alpha):
    # Compute absolute prefix majorants. The centre determinant and rank-one sound
    # inverse are evaluated on |s|=16 by the reverse triangle inequality.
    R0=R(16)
    r.order(188)
    I=Mat([[1,0,0],[0,1,0],[0,0,1]])
    for i,kind,m in pieces(data,'mono'):
        def absolute(fn):
            return Mat([[fn(x)+R0*fn(y)+R0*R0*fn(z) for x,y,z in row] for row in m])
        if kind=='sound':
            residue=absolute(lambda u:abs(u.p[0]))
            v=Mat([[residue[1,k]] for k in range(3)])
        if i>=12:
            m=[[tuple(sum(m[j][j][h] for j in range(3) if j!=p) if p==q else -m[q][p][h] for h in range(3))
                for q in range(3)] for p in range(3)]
        A=[absolute(lambda u:abs(u.p[k])) for k in range(r.N+1)]
        bound=absolute(lambda u:u.mag)
        rate=max(sum(row).upper() for row in bound.tolist())
        assert rate<r.N+1
        if kind=='center':v=Mat([[1],[3],[2*R0]])
        y=[v];total=v
        for j in range(1,r.N+1):
            t=A[j]*v
            for k in range(1,j):t+=A[j-k]*y[k]
            if kind=='center':
                W=A[0]+j*I
                den=R(j)*(2*j+3)*abs(2*j-1-32)/4
                def cofactor(a,b):
                    l,h=[k for k in range(3) if k!=b]
                    p,q=[k for k in range(3) if k!=a]
                    return (W[l,p]*W[h,q]+W[l,q]*W[h,p])/den
                t=Mat([[cofactor(a,b) for b in range(3)] for a in range(3)])*t
            elif kind=='sound':
                dist=abs(j+1-alpha-R0*alpha)
                assert dist>0
                t=(I+A[0]/dist)*t/j
            else:t=t/j
            y.append(t); total+=t
        extra=rate*max(a.upper() for a in total.entries())/(r.N+1-rate)
        v=Mat([[(a+extra).upper()] for a in total.entries()])
        if i==11:end=v
    upper=(end.transpose()*v)[0,0]
    for j in range(1,18):
        upper*=(1+2*R0/(2*j-1))*(1+alpha*R0/(j+1-alpha))
    print('independent majorant',ctx.prec,upper.str(14))
    assert 18-R(1)/2>16 and 19-alpha>16*alpha and upper<R('1e104')
if __name__=='__main__':
    data,_=r.prep()
    a,n=[pad(p[0],R('1e-71')) for p in data[12][3:5]]
    alpha=(1-a)/r.ln(a,n,R(1))
    Path('alpha').write_text(alpha.str(62)+'\n')
    export(data,'mono',151)
    for bits in (256,512):
        ctx.prec=bits
        majorant(data,alpha)
        sp.run(['./rectangles',str(bits)],check=True)
