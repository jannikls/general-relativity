"""Verify both TS connection identities on the serialized decimal midpoints.
This is a numerical redundancy test. Rigorous enclosures come from Arb.
"""
if not __debug__: raise SystemExit("Unoptimized Python required")
from decimal import Decimal as D, localcontext
from pathlib import Path
import mpmath as mp

def check():
    table={}
    with mp.workdps(85),localcontext() as ctx:
        ctx.prec=85
        for line in Path('scattering.txt').read_text().splitlines():
            z=line.split()
            if z[0]!='MODE':
                continue
            key=tuple(map(int,z[1:5]))
            entries=[mp.mpf(str(sum(map(D,u[1:].split(']')[0].split(',')))*D('5e-46'))) for u in z[6:13]]
            table[key]=(entries[0],*(mp.mpc(*entries[j:j+2]) for j in (1,3,5)))
        if len(table)!=160:
            raise ValueError('incomplete table')
        for (spin,l,m,s),(L,T,A,h) in table.items():
            if s==2:
                continue
            a=mp.mpf(spin)/1000
            d=2*mp.sqrt(1-a*a)
            w=m*(1+d/2)/(2*a)
            U,W,J,g=table[spin,l,m,2]
            P=mp.fprod(j-4j*w for j in (2,1,0,-1))
            H=-(L*(L+2)-3*m*m*a*a)/2-1j*(2*L*m*a+6*w)
            # Finite part after four ordinary derivatives in the outgoing gauge.
            b1=-2+2j*m*a
            b2=2j*w*d
            def F(i):return i*(i-1+b1)-L-3j*m*a
            def G(i):return b2*(i-3)
            y=[0,0,1]
            z=[1,L+3j*m*a,0]
            for i in (3,4):
                y.append((F(i-1)*y[-1]+G(i-2)*y[-2])/(i*(i-2)))
                source=-(2*i-2)*y[i]+(2*i-3+b1)*y[i-1]+b2*y[i-2]
                z.append((F(i-1)*z[-1]+G(i-2)*z[-2]+H*source)/(i*(i-2)))
            pairs=[(U,L-4),(h,H),(g,mp.conj(H)),(P*W,-2*H*T),
                   (P*J,24*(T*z[4]+A*y[4])+50*T*H*y[4])]
            for i,(x,y) in enumerate(pairs):
                if abs(x-y)>mp.mpf('1e-40')*(1+abs(x)+abs(y)+abs(P)):
                    raise ValueError(('decimal TS',spin,l,m,i,mp.nstr(x-y,8)))
    return len(table)//2
if __name__=='__main__':
    print(check(),'paired modes checked')
