"""Generate outward rational optical node inputs from the two precisions."""
from monotone import xs,measure,read,Ball
def block():
    rows={x:[] for x in xs}
    for path in ('nodes-left-linux-A.log','nodes-right-linux-A.log','fine-linux-A.log'):
        for t in read(path).split('BEGIN ')[1:]:
            (p,k),v=measure(t)
            rows[k].append(v)
    for x in xs:
        assert len(rows[x])==2
        y=Ball(min(z.lo for z in rows[x]),max(z.hi for z in rows[x]))
        lo,hi=y.show(16)[1:-1].split(', ')
        yield '  {%d,"%s","%s"},'%(x,lo,hi)
if __name__=='__main__':print(*block(),sep='\n')
