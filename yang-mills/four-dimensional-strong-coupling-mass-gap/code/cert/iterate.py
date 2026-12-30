"""Generate a second table from the product cap. Pipe the integer system to iterate.cpp."""
from finite import Rows,states,key,U
from pathlib import Path
import tempfile,subprocess,sys
def generate(exe):
    O=Rows(1150,1026,[0,269,348,446,569,692],[0,80,165,260,372,528],1004)
    S=list(states(20))
    idx={s:i for i,s in enumerate(S)}
    caps=[O.cap(s) for s in S]
    env={}
    def ref(t):
        if t not in idx:t=key(*t[:4])
        if t not in idx:
            idx[t]=len(caps);caps.append(O.cap(t))
        return idx[t]
    with tempfile.TemporaryFile('w+') as tmp:
        for i,s in enumerate(S):
            for act in O.actions(s):
                print(i,len(act),file=tmp)
                for row in act:
                    print(len(row),*(v for k,w in row for v in (env.setdefault(k,len(env)),w)),file=tmp)
        print(-1,0,file=tmp)
        rows=[[(ref(t),z) for t,z in O.envelopes(k)] for k in env]
        print(len(S),len(caps),len(rows),file=tmp)
        print(*caps,file=tmp)
        for group in rows:
            print(len(group),*(v for pair in group for v in pair),file=tmp)
        tmp.seek(0)
        cmd=[str(Path(exe).resolve())]
        values=list(map(int,subprocess.check_output(cmd,stdin=tmp).split()))
    from verify3 import validate
    F,hist=validate(O,20,values)
    V,_,restricted,W=O.root(F)
    loads=[sum(n for k,n in enumerate(W) if k&(1<<i)) for i in range(6)]
    assert V*10000<87*U**2 and restricted*10**6<3660*U**2
    assert max(loads[:4])*10**6<3489*U**2 and max(loads[4:])*10**6<2942*U**2
    assert [V,restricted,max(loads[:4]),max(loads[4:])]==[86736462159246780907484648,36595433928909933893772060,34884188802670875047110147,29416587394775490366473845]
    print('Independent table, root numerators',V,restricted,max(loads[:4]),max(loads[4:]))
if __name__=='__main__':generate(sys.argv[1])
