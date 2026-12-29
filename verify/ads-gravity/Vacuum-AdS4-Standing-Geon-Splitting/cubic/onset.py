if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""First two nontrivial slow-time jets without a mode cutoff (balanced sector)."""
__author__ = "Jannik Schilling"
from ads4_vac_covariant import (Q, check, shell, norm, third, project, product_factor,
                                total, name, combinations_with_replacement)
def run():
    initial={('P',2,0,0):Q(1),('P',2,1,0):Q(1,4)}
    # z = a - i tau b - tau^2 d + ... . Only P even m=0 is sourced.
    modes=[i for w in (3,5,7,9) for i in shell(w,0) if i[0]=='P']
    b={i:Q(0) for i in modes}
    d=b.copy()
    for j,k in combinations_with_replacement(modes,2):
        for l in modes:
            if sum(i in initial for i in [j,k,l])<2: continue
            keys=[(j,1),(k,1),(l,-1)]
            w,_=total(keys)
            if w not in [3,5,7,9]: continue
            if (not all(i in initial for i in (j,k,l))) and w!=9: continue
            if w==9: continue
            E=third(keys)
            for i in shell(w,0):
                if i not in b: continue
                q=project((i,1),E)/(norm((i,1))*product_factor(keys))
                b[i]+=q*initial[j]*initial[k]*initial[l]
    for j,k in combinations_with_replacement(modes,2):
        for l in modes:
            keys=[(j,1),(k,1),(l,-1)]
            if total(keys)!=(9,0): continue
            x,y,z=[initial.get(i,0) for i in (j,k,l)]
            t=b[j]*y*z+x*b[k]*z-x*y*b[l]
            if not t: continue
            E=third(keys)
            for i in shell(9,0):
                if i not in b: continue
                q=project((i,1),E)/(norm((i,1))*product_factor(keys))
                d[i]+=t*q/2
    for w,jet in [(7,b),(9,d)]:
        e=0
        for i in shell(w,0):
            if i in b:
                print(name(i),jet[i])
                e+=w*norm((i,1))*jet[i]**2
        check(e>0,'shell',w)
        print('leading energy',w,e,float(e))
        if w==7: print('leading moment gain',120*e/7)
if __name__=='__main__': run()
