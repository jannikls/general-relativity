"""Use the stored boxes, recompute finite spectral inclusions around their printed centers.
No mode() calls. The finite Schur residuals and analytic derivatives come from poles.py.
"""
import json,re
import flint
from flint import arb as R,acb as C,ctx,acb_mat
from poles import calc
ctx.prec=800;ctx.threads=1
def check(ok,*label):
    if not ok:raise RuntimeError(label)
def read(z):return json.load(open('cert/'+z+'.json'))
def decode(t):
    m=re.fullmatch(r'(\[.*?\]) ([+-]) (\[.*?\])j',t)
    if m:return C(R(m[1]),R(m[3])*(1 if m[2]=='+' else -1))
    return C(R(t))
def mat(a):return acb_mat(a)
def inclusion(w,A,a,l,N,L,bits):
    # Independent enlarged radius, check all real row inequalities without max on balls
    s=R(2)**(126-bits)
    h=R(0,s);X=C(h,h);w0,A0=w.mid(),A.mid()
    check((w0+X).contains(w) and (A0+X).contains(A),'containment')
    f,D=calc(a,l,N,L,w0,A0)
    B=mat(D).inv()
    u=B*mat([[f[0]],[f[1]]])
    _,J=calc(a,l,N,L,w0+X,A0+X)
    T=mat([[1,0],[0,1]])-B*mat(J)
    bounds=[]
    for i in [0,1]:
        k=sum(abs(T[i,j].real)+abs(T[i,j].imag) for j in [0,1])
        for j in [0,1]:
            z=k+abs(u[j,0])/s
            check(z.is_finite() and z<1,bits,a,l,N,i,j,z)
            bounds.append(float(z.upper()))
    # certify image lies in the actual printed rectangle by its minimum half-width
    for i,q in enumerate([w,A]):
        v=s*sum(abs(T[i,j].real)+abs(T[i,j].imag) for j in [0,1])
        check(v+abs(u[i,0].real)<q.real.rad() and v+abs(u[i,0].imag)<q.imag.rad(),'image',bits,a,l,N,i,v,q)
    return max(bounds)
n=0
for name in ['roots','rings','phases']:
    for a,b in zip(read('arb256')[name],read('arb512')[name],strict=True):
        check(set(a)==set(b))
        for k,t in a.items():
            if isinstance(t,str) and t.startswith('['):
                check(R(t).overlaps(R(b[k])) and R(t).is_finite() and R(b[k]).is_finite())
                n+=1
            else:check(t==b[k])
        if name=='phases' and b['n']==28:
            for tag,c in [('cubic',240),('quartic',192)]:
                print(b['beta'],tag,'slope diff',float(R(b[tag+'_slope'])-c*R(3).sqrt()))
ratios={256:[],512:[]}
for a,b in zip(read('poles256')['roots'],read('poles512')['roots'],strict=True):
    check(a['spin']==b['spin'] and a['l']==b['l'])
    for p in ['coarse_','']:
        for k in ['w','A']:
            check(decode(a[p+k]).overlaps(decode(b[p+k])))
            n+=2
        for bit,row in [(256,a),(512,b)]:
            N,L=(360,18) if p else (720,26)
            ratios[bit].append(inclusion(decode(row[p+'w']),decode(row[p+'A']),R(row['spin']),row['l'],N,L,bit))
    print(a['spin'],a['l'],ratios[256][-2:],ratios[512][-2:])
check(n==433)
for bit in ratios:
    check(len(ratios[bit])==90)
    print(bit,'worst enlarged ratio',max(ratios[bit]),'stored max estimate',max(max(x['inclusion']) for x in read('poles'+str(bit))['roots']))
print('PASS',n,'real overlaps, 180 inclusions')
