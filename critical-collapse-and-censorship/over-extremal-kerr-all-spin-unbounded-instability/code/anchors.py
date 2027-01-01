"""Independent Arb radial check at representative boundary points and angular midpoints."""
from wind import *
ctx.prec=int(sys.argv[1])
rows=[]
for s in (1,2):
    for m in (0,1,2):
        for w in [complex(m*.5,.1),5+2j,1.5+4.2j,-2+2j]:
            worst=R(0);count=0
            discs=isolated(s,m,w,1e-10,7,18)
            assert discs
            for z,g,rr in discs:
                # Same dyadic (w,E) on both sides. E need not itself be a root.
                Z=radial(s,m,R(1),C(w),z,125)
                f,df=tube(s,m,w,0,complex(z),0,22 if abs(w)>3.5 else 16,63 if abs(w)>3.5 else 42)
                assert Z.is_finite() and df<abs(f) and abs(Z-C(f))<R(df),(w,z,Z,f,df)
                count+=1
                worst=max(worst,(abs(Z-C(f))/df).upper())
            rows.append(dict(s=s,m=m,w=str(w),count=count,ratio=str(worst)))
            print(rows[-1],flush=True)
emit('anchors'+sys.argv[1],rows)
