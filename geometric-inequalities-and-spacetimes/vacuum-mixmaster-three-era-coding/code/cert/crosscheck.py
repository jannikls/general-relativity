"""Verify the independently directed enclosures against the primary bins."""
from verify import *
S=10**10
def interval(a,b,limit=250):
    lo,hi=int(a),int(b)
    require(0<=hi-lo<=limit,(lo,hi))
    return lo,hi

def delta(a,b):
    return max(a[0]-b[1],b[0]-a[1],0),max(a[1]-b[0],b[1]-a[0])

def overlap(a,b):
    require(max(a[0],b[0])<=min(a[1],b[1]),(a,b))

def bin8(n):
    return n*100,(n+1)*100

def read_trace(trace,version):
    data=json.loads((TRACE).read_text())[0][2]
    tokens=iter([line.split() for line in trace.splitlines()])
    def row(*fields):
        line=next(tokens)
        require(line[:len(fields)]==list(map(str,fields)),line)
        return line[len(fields):]
    roots=[]
    for mode in ('autonomous','scheduled'):
        auto=mode=='autonomous'
        require(not row(mode) and not row('FLINT',version))
        for bits in (256,512):
            require(not row('bits',bits) and not row('passive',7172))
            steps=0
            records={}
            now=[]
            minima=[S*5]*3
            for w,u0,legs,_,_ in data:
                require(not row('word',w))
                ratios=[];weyl=[];last=0
                for j in range(len(legs)+1):
                    if j:
                        b,time,n,ex,r,*xyz=legs[j-1]
                        t1,t2,x1,x2=row('root',b)
                        root=interval(t1,t2,1);amp=interval(x1,x2,1)
                        require(root[0]>last and amp[0]>6463948388 and amp[1]<132*S//100)
                        now.append((w,b,root,amp))
                        witness=interval(*row('post',b))
                        require(witness[0]>52*S//100)
                        if auto:
                            ends=interval(*row('autoexit',b),limit=1)
                            require(ends[0]>root[1])
                        else:
                            ends=bin8(ex)
                            require(root[1]<time*100<ends[0])
                            overlap(witness,bin8(n))
                        last=ends[1]
                        require(last<1088*S)
                    fields=row('sample',j)
                    era=j in (0,int(w[0]),sum(map(int,w[:2])))
                    require(len(fields)==8+2*era)
                    val=[interval(*fields[k:k+2]) for k in range(0,len(fields),2)]
                    if not j:overlap(val[0],bin8(u0))
                    elif not auto:
                        for a,v in zip(val,[r,*xyz]):overlap(a,bin8(v))
                    p=sorted(val[1:4])
                    require(p[0][1]<-S//5 and p[1][0]>3*S//10 and p[2][0]-p[1][1]>12*S//100)
                    require(p[2][0]*S<=p[1][1]*val[0][1] and p[2][1]*S>=p[1][0]*val[0][0])
                    if era:
                        if w[len(ratios)]=='1':
                            require(val[0][1]<174*S//100 and val[4][1]<-118*S//1000)
                        else:
                            require(val[0][0]>237*S//100 and val[4][0]>-92*S//1000)
                        ratios.append(val[0]);weyl.append(val[4])
                records[w]=ratios,weyl
                count,res,lo,hi=map(int,row('end',w))
                steps+=count
                require(res>=174 and 1088*S<lo<=hi<1101*S and 0<count<2000)
            require(len(now)==36 and steps==10657)
            if roots:require(now==roots,'root disagreement')
            roots=now
            names=list(records)
            for i,b in enumerate(names):
                for a in names[:i]:
                    first=next(j for j in range(3) if a[j]!=b[j])
                    diffs=[delta(u,v) for u,v in zip(records[a][0],records[b][0])]
                    k=delta(records[a][1][first],records[b][1][first])
                    x,y,g,h=row('pair',a,b)
                    overlap(interval(x,y),[max(t[m] for t in diffs) for m in (0,1)])
                    overlap(interval(g,h),k)
                    minima=[min(u,v) for u,v in zip(minima,[diffs[0][0],max(t[0] for t in diffs),k[0]])]
            require(minima[0]>364390410 and minima[1]>(9965230240 if auto else 9965346330) and minima[2]>318339830,minima)
            print(mode,bits,steps,'steps, 36 roots, 28 pairs. Lower bounds / 1e10',*minima)
        require(not row('verified'))
    require(next(tokens,None) is None)
    return roots


def require(x,msg='trace test'):
    if not x: raise ValueError(msg)
def schedule():
    data=json.loads(TRACE.read_bytes())[0][2]
    return ''.join(w+' '+' '.join(str(l[j]) for l in legs for j in [1,3])+'\n' for w,_,legs,_,_ in data)
if __name__=='__main__':
    text=(HERE/'independent.txt').read_text()
    read_trace(text,'3.0.1')
    for profile in COMPILER:
        info=json.loads((HERE/(profile+'.json')).read_text())
        audit(profile,info,archive(TRACE.read_bytes(),profile),snapshot())
        d=info["independent"]
        require(d['source']==digest((HERE/'independent.cpp').read_bytes()))
        require(d['schedule']==digest(schedule().encode()))
        require(d['trace']==digest((text if profile!='darwin-clang' else text.replace('FLINT 3.0.1','FLINT 3.6.0')).encode()))
        require(info==json.loads(RECEIPTS.read_text())[profile])
    print("Both independent passes match on three platforms.")
