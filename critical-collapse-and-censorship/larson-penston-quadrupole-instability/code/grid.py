"""Reproduce the rational predictors. Samples are guides only."""
from pathlib import Path
from fractions import Fraction as F

def grid():
    pts=[(0,F('0.352156330336'))]+sorted((round(F(q)*10**9),F(s)) for q,s in (row.split() for row in Path('samples.tsv').read_text().splitlines()))
    def predict(x):
        three=sorted(pts,key=lambda pair:abs(pair[0]-x))[:3]
        def eval_at(t):
            r=0
            for q,v in three:
                for h,_ in three:
                    if h!=q:v*=F(t-h,q-h)
                r+=v
            return r
        return round(eval_at(x)*10**9),round((eval_at(x+1000)-eval_at(x-1000))*500000000000)
    lo=140000
    while lo<10600000:
        width=min(lo*56//1000,320000,10600000-lo)
        mid=lo+width//2
        h=min(mid*52//1000,330000)
        idx=mid//530000
        h=min(h,529000-abs(mid-530000*idx-265000))
        R=min(92000,h*11//10)
        num,slope=predict(mid)
        yield ' '.join(map(str,(idx,lo,lo+width,mid,h,num,slope,R,round(F(590000000,mid)))))
        lo+=width

if __name__=='__main__':Path('grid.txt').write_text(''.join(f'{r}\n' for r in grid()))
