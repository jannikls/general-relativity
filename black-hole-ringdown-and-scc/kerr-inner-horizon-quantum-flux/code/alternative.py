"""Second evaluation of all off-axis sign budgets. No imports from the other reducers."""
import csv, json, re
from collections import defaultdict
from pathlib import Path
from flint import arb as A, ctx
if not __debug__: raise RuntimeError('Assertions required')
D = Path(__file__).resolve().parent/'data'
def records(name):
    with open(D/(name+'.tsv')) as f:
        return {(int(r['spin'][-2:]),int(r['degrees'])):r for r in csv.DictReader(f,delimiter='\t')}

def upper_data(name):
    # Combine the upper integers before conversion to balls.
    terms=defaultdict(list)
    for line in (D/(name+'.jsonl')).read_text().splitlines():
        worker,job,rows=json.loads(line)
        s,bits=map(int,job.split()[:2])
        assert worker==name
        for row in rows:
            w=row.split()
            if w[0] not in ('tail','mode'):continue
            i,j=(88,0) if w[0]=='tail' else tuple(map(int,w[1:3]))
            for k,entry in enumerate(w[-2:]):
                lo,hi,scale=map(int,re.fullmatch(r'\[(\d+),(\d+)\]e-(\d+)',entry).groups())
                assert 0<=lo<=hi<=lo+1 and hi>0
                terms[s,i,j,k,scale].append((bits,hi))
    out=defaultdict(dict)
    for (s,i,j,k,scale),v in terms.items():
        assert sorted(b for b,_ in v)==[384,512]
        out[s,i,j][k]=A(max(x for _,x in v))/10**scale
    return out

def outer():
    bounds=defaultdict(list)
    for bits in (384,512):
        q=defaultdict(lambda:[A(0),A(0)])
        for row in (D/f'outer-{bits}.tsv').read_text().splitlines()[1:]:
            kind,spin,_,_,x,dx,y,dy=row.split('\t')
            s=int(spin)
            pair=[A(x)+A(dx),A(y)+A(dy)]
            assert len(pair)==2
            for i in range(2):
                if kind=='total':
                    bounds[s,i].extend([q[s][i],pair[i]])
                else:q[s][i]+=pair[1 if kind=='tail' else i]
    return {k:max(x.upper() for x in v) for k,v in bounds.items()}

def geometric(N,r,degree):
    x=(-r).exp()
    z=1/(1-x)
    first=x*z*z
    second=x*(1+x)*z**3
    return (-N*r).exp()*((N*z+first) if degree==1 else (N*N*z+2*N*first+second))

def verify():
    pos,ends=records('positive'),records('brackets')
    seen=set()
    with ctx.workprec(256):
        pi=A.pi()
        outside=outer()
        for s in (90,95,99):
            for i in (0,1):
                assert outside[s,i]<A(next(r['smallq_outer_charge'] for (u,t),r in pos.items() if u==s and (t==90)==i))
        sums=defaultdict(lambda:A(0))
        for (s,l,m),v in upper_data('gain').items():
            sums[s,l==40]+=v[0]+v[1]
        for (s,t),r in ends.items():
            if s==99:continue
            _,eta,K,H={90:(90,'1.253','8.131',226),95:(95,'1.447','13.839',130)}[s]
            rate=A(K)*3/5
            assert A(eta)*2/5>A('0.5') and rate*13>9
            uv=11*H**2*(A(5)/3)**4*13**3*(-13*rate).exp()/(rate-A(3)/13)
            assert uv<A('1e-16')
            cost=sums[s,False]+sums[s,True]+uv
            assert cost<A(r['cap']) and A(r['T5_upper'])+A(r['band_upper'])+cost<0
            seen.add((s,t))
        for name in ('trace','loss'):
            data=upper_data(name)
            for (s,t),r in (pos if name=='trace' else {(99,15):ends[99,15]}).items():
                a=A(s)/100
                d=(1-a*a).sqrt()
                beta=2*pi*(1-d)/d
                O=(1+d)/(2*a)
                angle=pi*t/180
                N=A('88.5')
                v=A('2.115')
                strip=2*geometric(N,A('0.9'),2)+geometric(N,A('0.234'),1)/((v/2).exp()-(-v/2).exp())
                strip*=A('1.01')*110*(6 if t==15 else 4)/(16*pi**2*(1-d)*beta**2)
                assert strip<data[s,88,0][1]
                finite=A(0)
                for (u,l,m),pair in data.items():
                    if u!=s or l==88:continue
                    if t==15:
                        finite+=pair[0]*pair[1]
                        continue
                    if l==m and 11<=l<={90:30,95:20,99:10}[s]:continue
                    if t==90 and (l+m)%2:continue
                    n=A(l)+A('0.5')
                    ceiling=m*O+(12+3*(n/A('6.5')).log())/beta
                    energy=(n*n-m*m+max(A(0),(a*ceiling)**2-m*m)).sqrt()
                    assert energy<=pair[1],(l,m,s,energy,pair[1])
                    finite+=pair[0]*(1/(2*(1-angle.cos()))+energy/angle.sin())
                cost=finite+strip+outside[s,int(t==90)]
                assert cost<A(r['cap' if t==15 else 'full_charge'])
                assert A(r['T5_lower'])+A(r.get('panel_lower','0'))-cost>A(r.get('T_lower_strict',r.get('T_lower')))
                seen.add((s,t))
        assert seen==set(pos)|set(ends) and len(seen)==12
    print('PASS second reduction of all twelve off-axis budgets and signs')
if __name__=='__main__':verify()
