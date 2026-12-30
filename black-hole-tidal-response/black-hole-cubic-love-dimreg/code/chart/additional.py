"""Tests blind to published fit coefficients."""
from four import *
def generator(check,arb):
    # Apply the infinitesimal rotation to each of four external legs.
    # Odd-B amplitudes vanish by T. Only odd-B starting states need a test.
    @cache
    def amplitude(labels):
        a,b,c=map(mean,weak(labels))
        return a+b+c,a+b
    tests={}
    for ranks in [(2,2,2,2),(2,2,2,4),(2,2,3,3)]:
        total=nontrivial=fault=selective=0
        for ms in product(*(range(-n,n+1) for n in ranks)):
            if sum(ms):continue
            for mask in range(16):
                if mask.bit_count()%2==0:continue
                q=[]
                for leg in range(4):
                    labels=tuple(sorted('EB'[(mask^(1<<leg))>>i&1]+str(n)+str(ms[i]) for i,n in enumerate(ranks)))
                    x,y=amplitude(labels)
                    sign=1-2*((mask>>leg)&1)
                    mixed=len(set(s[:2] for s in labels))==4
                    q.append((sign*x,sign*y,sign*(y if mixed else x)))
                total+=1
                nontrivial+=int(any(x for x,_,_ in q))
                fault+=int(bool(sum(y for _,y,_ in q)))
                selective+=int(bool(sum(z for _,_,z in q)))
                assert not sum(x for x,_,_ in q)
                check(sum((arb(x) for x,_,_ in q),arb(0)),arb(0))
        tests[''.join(map(str,ranks))]=[total,nontrivial,fault,selective]
    assert tests['2233'][2]==0 and tests['2233'][3]>0
    return tests
def fresh(records,ratio):
    out=[]
    for r in records:
        a=r['legs'].split(',')
        val=mean(sum(weak(a),zero))*bridge(a)
        factor=1+sum(Q(1,int(s[1])) for s in a if s[0]=='B')/(r['N']-1)
        out.append([r['legs'],str(val),str(factor),str(ratio(r['ms'])-val*factor)])
    return out
def ranktest(records,ratio):
    equations=[]
    for i in [0,11,12]:
        r=records[i];labels=r['legs'].split(',')
        data=ops('EEBB2222',labels)
        assert not data[1]
        exchange=ratio(r['residues'][0][4])*Q(48,35)/1080 if i else Q(0)
        equations.append([data[0],data[2],(ratio(r['ms'])-exchange)/bridge(labels)])
    a,c=fit(equations)
    assert a==Q(8,315) and c==-Q(76,4725)
    assert 108*a+162*c==Q(24,175)
    return [str(a),None,str(c)]
