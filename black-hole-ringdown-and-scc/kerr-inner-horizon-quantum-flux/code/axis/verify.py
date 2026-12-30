from fractions import Fraction as Q
from pathlib import Path
from math import ceil, floor
import re
from axis.budget import PI_LO, PI_HI, budget, uv_loss, root
import axis.bracket as tail
base=Path(__file__).parent
ROOTS = ("0.8619698595246", "0.86196985952495")
J0 = (16,16,16,27,34,38,41,44,44,47,47,49,49,51,51)
def decode(box, power):
    m = re.fullmatch(r"\[(-?\d+),(-?\d+)\]e-"+str(power),box)
    assert m, box
    lo, hi = map(int,m.groups())
    assert lo <= hi
    return lo,hi


def panels(raw, first, stop, gt=False):
    keys = {(a,l,j) for a,start in first.items()
            for l,k in enumerate(start) for j in range(k,stop)}
    values = {}
    for line in raw.splitlines():
        a,l,j,n,m,box,*etc = (("0.90 " if gt else "")+line).split()
        l,j,n,m = map(int,(l,j,n,m))
        key = a,l,j
        assert key in keys and 0 < n <= 300 and m > 0 and len(etc)==4
        keys.remove(key)
        for v,power in zip(etc,(36,28,28,28)):
            assert decode(v,power)[1]>=0
        values[key] = decode(box,32)
    assert not keys
    return values


def reduce_F(values,a,charge):
    pair = [Q(sum(v),10**32) for v in zip(*(y for k,y in values.items() if k[0]==a))]
    assert len(pair)==2 and pair[0] <= pair[1] and charge > 0
    return pair[0]-charge,pair[1]+charge


def convert(a,F):
    D = 1-Q(a)**2
    dl, dh = root(D,10**70)
    assert 0 < dl < dh < 1
    scale = D/(16*PI_HI*(1-dl)**2),D/(16*PI_LO*(1-dh)**2)
    products = [t*x for t in scale for x in F]
    return min(products),max(products)


def pretty(interval, places=24):
    def fmt(x):
        return ("-" if x<0 else "")+str(abs(x)//10**places)+"."+str(abs(x)%10**places).zfill(places)
    return "["+fmt(floor(interval[0]*10**places))+", "+fmt(ceil(interval[1]*10**places))+"]"


def test_changes(raw):
    first,rest = raw.split("\n",1)
    for altered in (rest,first+"\n"+raw,first.replace("]e-32","]e-31")+"\n"+rest,
                    re.sub(r"\[[^]]*\]e-32","[1,0]e-32",first)+"\n"+rest):
        assert altered!=raw
        try:
            panels(altered,{"0.90":(16,)*15},101,True)
        except AssertionError:
            continue
        raise AssertionError("missed table fault")
    print("Rejected missing, duplicate, scale-shifted and reversed interval rows.")



def verify():
    raw=(base/'paired.tsv').read_text()
    test_changes(raw)
    val=panels(raw,{'0.90':(16,)*15},101,True)
    lo,hi=convert('0.90',reduce_F(val,'0.90',Q(2700+10+11000+20,10**21)))
    assert Q('-2.323817858098887118009e-6')<=lo<hi<=Q('-2.323817858098555210280e-6')
    poles={90:(lo,hi)}
    tail.verify()
    before=tail.FIRST
    try:
        tail.FIRST=[j-4 for j in before]
        assert tuple(tail.FIRST)==J0
        costs=[f() for f in (tail.infrared,tail.low,tail.high,tail.mid,tail.ultraviolet)]
        assert min(costs)>0 and sum(costs)<Q('6e-16')
    finally:tail.FIRST=before
    val=panels((base/'refine.tsv').read_text(),dict.fromkeys(ROOTS,J0),91)
    for a,(l,h) in zip(ROOTS,[('1.62060e-17','4.14710e-17'),('-3.78581e-17','-1.25931e-17')]):
        x,y=convert(a,reduce_F(val,a,Q('6e-16')))
        assert Q(l)<x<y<Q(h)
        print(a,pretty((x,y),26))
    first=(33,33,33,44,47,49,51,52,53,54)
    val=panels((base/'grid.tsv').read_text(),dict.fromkeys(('0.95','0.99'),first),74)
    for s in (95,99):
        a='0.'+str(s)
        c=budget(a,first,Q('4.5'))
        lower=Q(sum(c[:-1])+min(c[-1],uv_loss(a,Q('4.5'))),10**18)
        poles[s]=convert(a,(reduce_F(val,a,lower)[0],reduce_F(val,a,Q(sum(c),10**18))[1]))
    for s,p in poles.items():print(s,pretty(p,27))
    return poles
