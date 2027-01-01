if not __debug__: raise SystemExit(90)
# canonical form of the second-order term on the Siklos wave
import sys; sys.argv=['x']; import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('siklos.py').read())
Py=pa(Hj(0,0,2),pm(kp(1,1,-1),Hj(0,0,1)),-1); Px=Hj(0,1,1); s4=s(4)
al=pm(s4,pa(pm(CUP(1),Py),pm(CUP(2),Px))); be=pm(s4,pa(pm(CUP(2),Py),pm(CUP(1),Px),-1)); n=(al,be)
gopA=lambda A:comp(Gop,A); I_=lambda g,f:{(g,0,0,0,0):f}
def Gpost(g,f): return {(g,)+k:pm(f,v) for k,v in Gop.items() if pm(f,v)}                 # f*G acting on generator g
def rowfix(i,y=Q(6)):
    r=dict((V2A,V2B)[i])
    for j,g in ((0,4),(1,5)):
        nn=pm(n[i],n[j]); t=gopA(I_(g,nn)); t=fa(t,Gpost(g,nn),-1)                       # [G, n_i n_j]
        t=fa(t,fm(n[i],gopA(I_(g,n[j])))); t=fa(t,fm(n[j],gopA(I_(g,n[i]))),-1)          # + n_i G n_j - n_j G n_i
        r=fa(r,{(k[0],k[1],k[2],k[3],k[4]+4):pm(con(y),f) for k,f in t.items()})
    return r

TUN=bool(os.environ.get('TUNED')); print('TUNED' if TUN else 'PLAIN',{k:os.environ.get(k) for k in ('FLAT','STATIC','PAR')}); wt=lambda k:sum(((k&MASK)>>(8*i)&255)*(((i-3)%J)+((i-3)//J)%2+((i-3)//J)//2) for i in range(3,NV))
print('operator monomials in V2: powers of p',sorted({(k[4],k[2],k[3]) for V in (V2A,V2B) for k in V}))
flat=lambda f:{k:v for k,v in f.items() if (k&255)==0}
Ty=(der(Px,3),der(Py,3)); Tx=(der(Px,2),der(Py,2)); g2=pa(pm(CUP(1),CUP(1)),pm(CUP(2),CUP(2))); sq2=lambda *t:psum(pm(x,x) for x in t); cross=pa(pm(Px,Ty[0]),pm(Py,Ty[1]))
B={'s^8 |d_y Psi|^2':pm(s(8),sq2(*Ty)),'s^8 |d_x Psi|^2':pm(s(8),sq2(*Tx)),'s^7 kap Psi.d_y Psi':pm(kp(1,1,7),cross),'s^6 kap^2 |Psi|^2':pm(kp(2,1,6),sq2(Px,Py))}
from flint import fmpq_mat
def fit(target,B):
    B={k:pm(g2,v) for k,v in B.items()}; nmz=list(B); 
    import itertools
    for r in range(1,len(nmz)+1):
        for sub in itertools.combinations(nmz,r):
            keys=sorted(set(target)|{k for n in sub for k in B[n]}); M=fmpq_mat(len(keys),r,[B[n].get(k,Q(0)) for k in keys for n in sub]); v=fmpq_mat(len(keys),1,[target.get(k,Q(0)) for k in keys]); G=M.transpose()*M
            if G.rank()<r: continue
            x=G.solve(M.transpose()*v)
            if M*x==v: return ' + '.join(f'({x[i,0]}) {n}' for i,n in enumerate(sub))
    return None
if TUN:
    show('V1 row a',VA); show('V2 row a',V2A); show('V2 row b',V2B); t=V2A.get((4,0,0,0,3),{})
    print('V2 = f p^3 * identity:',set(V2A)=={(4,0,0,0,3)} and set(V2B)=={(5,0,0,0,3)} and not pa(t,V2B[5,0,0,0,3],-1)); print('f/|g|^2 =',fit(t,B))
else: t=V2A.get((4,0,0,0,3),{})
fl=flat(t); print('kap^0 part = -72 |g|^2 s^8 (Hyyy^2+Hxyy^2):',not pa(fl,pm(con(-72),pm(g2,pm(s(8),sq2(Hj(0,0,3),Hj(0,1,2))))),-1))
print('soft weight + power of kap constant (=6):',{wt(k)+(k&255) for k in t},'; kap^0 weight',{wt(k) for k in fl},'; max weight of kap-terms',max([wt(k) for k in t if k&255],default=None))
V=VA.get((4,0,0,0,1),{}); print('V1: kap^0 part = -12 s^4 (c3 Hyyyy + ct3 Hxyyy):',not pa(flat(V),pm(s(4),pa(pm(CUP(1),pm(con(-12),Hj(0,0,4))),pm(CUP(2),pm(con(-12),Hj(0,1,3))))),-1),'; weights',{(k&255,wt(k)) for k in V})
print('hierarchy: V1 has only p^1 and no derivative operator:',set(k[1:] for k in list(VA)+list(VB))=={(0,0,0,1)})
if not TUN:
    n4=lambda V,g:{k:f for k,f in V.items()}; ok=True                    # p^4 part of plain C^3 = -12 n_i [G,n_j]
    for i,V in enumerate((V2A,V2B)):
        for j,g in ((0,4),(1,5)): ok&=not pa(V.get((g,0,0,0,4),{}),pm(con(-12),pm(n[i],der(n[j],0))),-1)
    print('plain C^3: p^4 part = -12 n_i d_u n_j :',ok)
    # which kinds of V2: subtract -12 p^4 n_i [G,n_j]
    for i,(V,nmr) in enumerate(((V2A,'a'),(V2B,'b'))):
        r=dict(V)
        for j,g in ((0,4),(1,5)):
            c=fa(gopA(I_(g,n[j])),Gpost(g,n[j]),-1); r=fa(r,{(k[0],k[1],k[2],k[3],k[4]+4):f for k,f in fm(pm(con(12),n[i]),c).items()})
        print('row',nmr,'after removing -12 p^4 n_i [G,n_j]:',{k:None for k in r}.keys()); 
        d=r.get((4+i,0,0,0,3),{}); print('   diagonal/|g|^2 =',fit(d,B),'; rest:',{k:len(f) for k,f in r.items() if k!=(4+i,0,0,0,3)})
if TUN:                                                            # closed form: F = Psi/s, G = s^2 d_y F, u = kap s F ; V2 = -72 p^3 s^6 R M R^T, R = rotation-dilation by (c3, ct3)
    Fy,Fx=pm(s(-1),Py),pm(s(-1),Px); print('F holomorphic (d_x Fx = -d_y Fy, d_x Fy = d_y Fx):',not pa(der(Fx,2),der(Fy,3)) and not pa(der(Fy,2),der(Fx,3),-1))
    gy,gx=pm(s(2),der(Fy,3)),pm(s(2),der(Fx,3)); uy,ux=pm(kp(1,1,1),Fy),pm(kp(1,1,1),Fx); L=lambda *t:psum(pm(con(c),f) for c,f in t); sqr=lambda f:pm(f,f)
    m11=pa(sqr(L((1,gy),(3,uy))),sqr(L((1,gx),(2,ux)))); m22=pa(sqr(L((1,gy),(2,uy))),sqr(L((1,gx),(3,ux)))); m12=L((-1,pm(gy,ux)),(-1,pm(gx,uy)),(-5,pm(ux,uy))); M=[[m11,m12],[m12,m22]]
    a_,b_=CUP(1),CUP(2)
    for sg in (1,-1):
        Rt=[[a_,pm(con(-sg),b_)],[pm(con(sg),b_),a_]]; T=[[psum(pm(pm(Rt[i][k],M[k][l]),Rt[j][l]) for k in (0,1) for l in (0,1)) for j in (0,1)] for i in (0,1)]
        ok=all(not pa((V2A,V2B)[i].get((4+j,0,0,0,3),{}),pm(con(-72),pm(s(6),T[i][j])),-1) for i in (0,1) for j in (0,1)); print('V2 = -72 p^3 s^6 R M R^T, orientation',sg,':',ok)
    dl=pa(pa(pm(m11,m22),pm(m12,m12),-1),sqr(pa(pa(sqr(L((1,gy),(Q(5,2),uy))),sqr(L((1,gx),(Q(5,2),ux)))),pa(sqr(uy),sqr(ux)),-Q(1,4))),-1); print('det M = (|D|^2 - |u|^2/4)^2:',not dl)
    v=pa(pa(pm(s(5),der(der(Fy,3),3)),pm(kp(1,5,4),der(Fy,3))),pm(kp(2,5,3),Fy)); w=pa(pa(pm(s(5),der(der(Fx,3),3)),pm(kp(1,5,4),der(Fx,3))),pm(kp(2,5,3),Fx))
    print('V1 = -12 p s^3 (s^2 F\'\' + 5 kap s F\' + 5 kap^2 F):',not pa(VA.get((4,0,0,0,1),{}),pm(con(-12),pa(pm(a_,v),pm(b_,w))),-1))
