from rat import *
from pathlib import Path
import subprocess,os
import rat
def eliminate(G,tab):
 k,l,m,n,h,T,x,y,j=G
 dd=(12*l*n+4*h*x)/(3+3*h)
 ee=(6*l*m+6*k*n-4*h*y)/(3+3*h)
 P=4*h*(j-x)+12*(k*m-l*n)-3*(k-n)*(h+1)
 C=4*(y*y-x*j)-T**4
 D=list(zip(*(tab[:5]+[tab[8]]+tab[5:8])))
 old=[k,l,m,n,h,dd,ee,T]
 inv=[[f.diff(v) for f in old] for v in D]
 qs=[C]+[P.diff(v) for v in D]
 assert not any((C.diff(v).a%P.a)%C.a for v in D)
 k,l,m,n,h,d,e,T=setup('k l m n h d e T')
 X=(3*(h+1)*d-12*l*n)/(4*h)
 Y=(6*l*m+6*k*n-3*(h+1)*e)/(4*h)
 J=(3*(h+1)*(d+k-n)-12*k*m)/(4*h)
 def sub(f):return f.sub([k,l,m,n,h,T,X,Y,J])
 assert not sub(P) and not sub(dd)-d and not sub(ee)-e
 ops=[list(map(sub,row)) for row in inv]
 cond=list(map(sub,qs))
 br={ij:list(map(sub,r)) for ij,r in zip(pairs,tab[9:])}
 def c(i,j,t):return asF(0) if i==j else br[i,j][t] if i<j else -br[j,i][t]
 for i,j in pairs:
    for s,w in enumerate(zip(*ops)):
        f=w[j].diff(ops[i])-w[i].diff(ops[j])-sum(u*v for u,v in zip(w,br[i,j]))
        if f:cond.append(f)
 print('base + dP + commutators',len(cond))
 assert len(cond)==47
 for i,j,z in combinations(I,3):
    for t in I:
        f=asF(0)
        for a,b,o in [(j,z,i),(i,j,z),(z,i,j)]:
            f+=c(a,b,t).diff(ops[o])+sum(c(a,b,u)*c(o,u,t) for u in I)
        if f:cond.append(f)
 print('including Jacobi',len(cond))
 assert len(cond)==59
 for v in sum(ops,[])+sum(br.values(),[])+cond:
    for f,p in v.b.factor()[1]:
        assert f in [T.a,h.a,(h+1).a]
 def read(poly):
    dic={}
    for s in poly.replace(' ','').replace('\n','').replace('-','+-').split('+'):
        if not s:continue
        row=[0]*8
        c=-1 if s.startswith('-') else 1
        for atom in s.strip('-').split('*'):
            name,_,power=atom.partition('^')
            if name.isdigit():c*=int(name)
            else:row['klmnhdeT'.index(name)]+=int(power or 1)
        dic[tuple(row)]=c
    return rat.ctx.from_dict(dic)
 for file in ['variable','constant']:
    src=Path(file+'.sing').read_text()
    raw=src.split('ideal I=')[1].split(';')[0].split(',')
    assert len(raw)==60 and raw[-1]=='1-i*T'
    for i,(r,f) in enumerate(zip(raw,cond)):
        p=read(r)
        assert f.a*p.leading_coefficient()==p*f.a.leading_coefficient(),(i,len(f.a),len(p))
    print(file,'all 59 verified up to rational units, inverse verified')
 # use independently assembled monic numerators and reverse generator order
 for param in [True,False]:
    base='(0,h)' if param else '0'
    head=f'ring R={base},(s,k,l,m,n,d,e,T),dp;\noption(redSB);\n'
    if not param:head+='number h=3;\n'
    values=[str(w.a*(1/w.a.leading_coefficient())) for w in reversed(cond)]
    program=head+'ideal A=1-s*T,'+',\n'.join(values)+';\nideal B=slimgb(A); B; size(B); dim(B); quit;\n'
    check=subprocess.run([os.environ['SINGULAR'],'-q'],input=program,capture_output=True,text=True,timeout=240,check=True)
    print(base,check.stdout[:200],check.stderr[:100])
    assert not check.stderr and check.stdout.split()==['B[1]=1','1','-1']
