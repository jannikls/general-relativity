from certify_css import *
if not __debug__: raise RuntimeError('optimization')
ctx.dps=145
p=[v+box(arb('1e-93')) for v in read('background_root')]
with open('../.tmp/he.raw','w') as stream:
    for y,knots in zip(endpoints(p),grid):
        for j,k in zip(knots,knots[1:]):
            x=acb(j)/4096; h=acb(k-j)/4096
            H=h*acb(33)/32
            P=coeffs(y,x,H,p,214)
            y=[q(arb(32)/33) for q in P]
            rec=[]
            validate(P,x,H,p,y,214,rec)
            e=rec[0][-1][0]/215
            if j==4096:
                y[1]=1+h*y[1]
                P[1]=1+H*P[1].left_shift(1)
            print(x.real.str(60),h.real.str(60),e.str(8),sep=';',file=stream)
            for q in P[:2]:print(';'.join(a.real.str(95) for a in q.coeffs()),file=stream)
print('HE extended patches OK')
