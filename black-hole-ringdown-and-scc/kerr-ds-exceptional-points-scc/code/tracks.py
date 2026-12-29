if not __debug__: raise RuntimeError("no optimization")
from modes import *
from fractions import Fraction
def check():
    seen={}
    seeds=set()
    # The 55 additional track nodes must be disjoint from E (c=2), D and N.
    reserved={tuple(map(Fraction,v)) for v in fixed.values()}
    with open('tracks.csv','w') as stream:
        writer=csv.writer(stream)
        writer.writerow('label ell_seed m x c b Re_s Im_s Re_L Im_L Re_Mw Im_Mw beta_mode'.split())
        for row in list(csv.reader(open('tracks_seeds.csv')))[1:]:
            label,l,m,u,v,p,s,t,L,J=row
            x,c,b=map(R,(u,v,p))
            key=tuple(map(Fraction,(u,v,p)))
            assert c>2 and key not in reserved, "overlap with modes survey"
            seed=key+(Fraction(s),Fraction(t))
            assert seed not in seeds, "duplicate frequency seed"
            seeds.add(seed)
            print(*row[:6],flush=True)
            extra=180 if x>R('.96') or c>=12 else 0
            s,L=witness(x,c,b,int(l),int(m),[C(s,t),C(L,J)],extra)
            roots=seen.setdefault(key,[])
            assert all(not s.overlaps(y) for y in roots)
            roots.append(s)
            *_,om,beta=physical(x,c,b,R(1),s)
            assert beta>0 and (beta>half or beta<half)
            print('beta_mode',beta.str(13))
            writer.writerow(row[:6]+[z.mid().str(17,radius=False) for z in [s.real,s.imag,L.real,L.imag,om.real,om.imag,beta]])
    assert sum(map(len,seen.values()))==55
if __name__=='__main__':check()
