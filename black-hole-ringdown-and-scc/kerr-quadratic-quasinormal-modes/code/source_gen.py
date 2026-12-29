"""Generate exact rotating source with smooth axis polynomials."""
import sys, gzip, hashlib, collections
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'base'))
import reduce_source as rs
def produce():
    u,r,A,W,E,x,R,J,S,St,H,Ht=rs.vs
    # S,St now stand for p and p_x. H,Ht are q and q_x.
    for mixed in (False,True):
        num,den=rs.reduce_all([rs.source(mixed)])[0]
        if den != ((7,0,3,7,1) if mixed else (6,0,0,7,1)): raise ArithmeticError(den)
        pol=rs.ctx.constant(0)
        # compose simultaneously
        terms=[u,r,A,W,E,x,R,J,(1+x)**2*S,-u*((1+x)**2*St+2*(1+x)*S),
               (1-x)**2*H,-u*((1-x)**2*Ht-2*(1-x)*H)]
        pol=num.compose(*terms)%rs.rel
        pol,rem=divmod(pol,(1-x*x))
        if rem or pol.degrees()[0]>0: raise ArithmeticError('axis')
        if not mixed: direct=pol
        else: pol-=direct*2*(r+A*x)**3
        print(mixed,len(pol),den,pol.degrees(),flush=True)
        vals=collections.defaultdict(list)
        for k,c in pol.terms():
            if k[6]+k[7]!=2 or sum(k[8:])!=2: raise ArithmeticError(k)
            indices=[t for t,d in enumerate(k[8:]) for _ in range(d)]
            if (indices[1]>=2)!=mixed or indices[0]>1: raise ArithmeticError(k)
            vals[(*indices,k[7],k[1],k[5])].extend([k[2],k[3],k[4],int(c)])
        blob=''.join(' '.join(map(str,(*key,*vals[key])))+'\n' for key in sorted(vals)).encode()
        target=Path(['direct.txt','mixed.txt'][mixed])
        target.write_bytes(blob)
        print(len(vals),target,len(blob),hashlib.sha256(blob).hexdigest(),flush=True)
if __name__=='__main__': produce()
