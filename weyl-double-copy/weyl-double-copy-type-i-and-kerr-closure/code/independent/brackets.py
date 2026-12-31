from rat import *
def test(G,ops,D,B,omega,curl,adjust,P9):
 eqs=[curl(ops,v,i,j) for i,j in pairs for v in list(zip(*ops))[:6]]
 eqs+=[omega(ops,D,i,j,a,b)-(j//2-i//2)*adjust(G[31:],i%2+j%2,a,b) for i,j in pairs for a,b in product(range(2),repeat=2)]
 eqs=list(filter(bool,eqs))
 print('nonzero',len(eqs))
 assert len(eqs)==48
 sol,left=reduce_rows(eqs,G,list(range(31,36))+list(range(11,31)),True)
 conditions=[f for f in left if not any(f.a.degrees()[11:])]
 for z in conditions:print('obstruction',len(z.a),'degree',max(sum(ix[2:]) for ix in z.a.to_dict()),'UW',z.part(6).part(8),'VY',z.part(7).part(9))
 Q=next(f for f in conditions if len(f.a)==224)
 assert not Q.part(6).part(8)-G[1]*(G[0]-1)/6
 assert all(not f*Q.part(6).part(8)-Q*f.part(6).part(8) for f in conditions)
 print('all derivative-free rows proportional to Q')
 assert max(sum(ix[2:]) for ix in Q.a.to_dict())==2
 assert Q.part(6).part(8) and not 4*Q.part(6).part(8)-Q.part(7).part(9)
 assert not any(Q.part(i).part(j) for i,j in combinations_with_replacement(range(6,10),2) if (i,j) not in [(6,8),(7,9)])
 rows=eqs+[Q.diff(v) for v in ops]
 jac=[[f.part(j) for j in range(36)] for f in rows]
 def sample(ls,count,defect):
    vals=list(map(fmpq,ls))+[fmpq(0)]*25
    assert not Q.ev(vals)
    J=lambda vs:[[v.ev(vs) for v in row] for row in jac]
    M=[r[11:] for r in J(vals)]
    R=[-w.ev(vals) for w in rows]
    assert fmpq_mat(M[:48]).rank()==21
    print('ranks',[(fmpq_mat(M[:i]).rank(),fmpq_mat([a+[b] for a,b in zip(M[:i],R[:i])]).rank()) for i in [48,52]])
    choose=[]
    for i in range(len(M)):
        if fmpq_mat([M[j] for j in choose+[i]]).rank()>len(choose):choose.append(i)
    block=fmpq_mat([M[j] for j in choose])
    print('block',choose,'det',block.det())
    assert len(choose)==25 and choose[-4:]==list(range(48,52))
    x=block.solve(fmpq_mat([[R[j]] for j in choose]))
    vals[11:]=x.entries()
    print('solution',vals[11:])
    assert not any(f.ev(vals) for f in rows)
    dX=fmpq_mat([[w.ev(vals) for w in row] for row in ops]).transpose()
    rhs=-(fmpq_mat([r[:11] for r in J(vals)])*dX)
    sub=fmpq_mat([rhs.tolist()[i] for i in choose])
    dv=block.solve(sub)
    assert fmpq_mat(M)*dv==rhs
    print('all 52 values and 208 derivatives compatible')
    bad=[]
    for i,j in pairs:
        for l in range(5):
            z=dv[5*j+l,i]-dv[5*i+l,j]+sum(B[i,j][v].ev(vals)*dX[6+l,v] for v in I)
            if z:bad.append(((i,j,l),z))
    print('bracket failures',len(bad),'first',bad[0],'support',[z[0] for z in bad])
    assert len(bad)==count and str(bad[0][1])==defect
    if count==14:
        tt=[fmpq(x) for x in open('balls.dat').read().split()]
        assert tt[:2]==[25,5] and tt[753:757]==[v.ev(vals) for v in B[0,1]] and tt[-1]==bad[0][1]
        A=fmpq_mat(25,25,tt[2:627]); U=fmpq_mat(25,5,tt[628:753])
        assert len(tt)==758 and A==block and A.det()==tt[627]
        print('serialized block det',A.det(),'row scales', [set(A[i,j]/block[i,j] for j in range(25) if block[i,j]) for i in range(25)])
        assert U==A*fmpq_mat([[x[i,0]]+dv.tolist()[i] for i in range(25)])
        print('full serialized 125 solutions certified')
 sample([2,4,0,0,0,0,fmpq(-175039,2808),0,0,0,0],14,'-6360224287585452959372098733598433954948360308247/978496693233966334931683334550795396278056971')
 sample([2,4,1,-1,3,2,fmpq(-251179,5616),1,2,3,4],30,'-1155608212317210296063184650037205954454017887152296128417088763/73209354568502915869172895463430824373514984033353739072')
