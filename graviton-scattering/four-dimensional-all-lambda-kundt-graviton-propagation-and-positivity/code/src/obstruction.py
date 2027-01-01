if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from check import *
from flint import fmpq_mat
# Columns are kept as differential polynomials until the last step.
def combine(rows):
    return {(i,)+k:w for i in physical for k,w in rows[i].items()}
def variation(rows,c,power=1):
    return {i:coefficient(rows[i],c,power) for i in physical}
def comm(z,w):
    O={i:pv(z[i-4]*sum(w[j-4]*jet(j) for j in physical),4) for i in physical}
    return {i:apply(free[i],O)-apply(O[i],free) for i in physical}
Qcols=[variation(algebraic,x) for x in ('_i','_j','_k')]
Bcols=[variation(V5,x) for x in ('_l','_m','_n')]
Taa,Tbb=[variation(V2,x,2) for x in ('_a','_b')]
Tab=variation(variation(V2,'_a'),'_b')
contact=[{i:L*r[i] for i in physical} for r in Qcols]
redefs=[comm(z,w) for z in (psi,Jpsi) for w in (psi,Jpsi)]
def specialize(col,scenario):
    def generate():
        for (i,A,B,d,m,h),z in combine(col).items():
            if scenario=='plane':
                if any(c[0]!='f' for c in m):continue
                A=B=0
            elif scenario=='flat':
                if "L" in m:continue
            yield (i,A,B,d,m,h),z
    return collect(generate())
def ranktest(cols,case,extra):
    vectors=[specialize(r,case) for r in cols+[Taa,Tbb,Tab]]
    rows=sorted(set().union(*vectors))
    n=len(cols)
    # Stream exact, unnormalized equations into a reduced basis. Last field
    # tracks each normalized row as a combination of original equations.
    basis={}
    saved=[]
    def eliminate(vec):
        for j,(r,c) in sorted(basis.items()):
            w=vec[j]
            if w:vec=[x-w*y for x,y in zip(vec,r)]
        return vec
    for k in rows:
        vec=[v0.get(k,Q(0)) for v0 in vectors]
        rem=eliminate(vec)
        if not any(rem):continue
        j=next(l for l,w in enumerate(rem) if w)
        basis[j]=([x/rem[j] for x in rem],k)
        saved.append(vec)
    r0=sum(i<n for i in basis)
    witness=[Q(0)]*n+[Q(1),Q(1),Q(0)]
    assert not any(eliminate(witness))
    # Solve transpose on independent pivot columns. Certify the unprojected equality.
    piv=sorted(basis)
    mat0=fmpq_mat([[r[i] for r in saved] for i in piv])
    x=mat0.solve(fmpq_mat([[witness[i]] for i in piv]))
    assert all(sum(x[l,0]*r[i] for l,r in enumerate(saved))==y for i,y in enumerate(witness))
    r1=fmpq_mat([r[:n+1] for r in saved]).rank()
    assert r1==r0+1
    print(case,"constant contacts",extra,"system",len(rows),"x",n,"rank",r0,"=>",r1,"all three targets",len(basis))
    if not extra:
        if case=="plane":assert r0==5
        if case=="all":assert r0==10
        # The witness uses the original row order, not pivot order.
        print("dual on (aa,bb,ab) = (1,1,0)")
        for j,(_,k) in enumerate(basis.values()):
            if x[j,0]:print(' ',x[j,0],k)
for scenario in ('plane','flat','all'):
    for extra in [False,True]:
        ranktest(contact+Bcols+redefs+(Qcols if extra else []),scenario,extra)
report("Obstruction including unrestricted constant quartic coefficients PASS")

# Principal three rows with q and s still symbolic, no restriction on L, t or grad q.
# Include ALL powers in the background constants, not just leading terms.
probe=[(('f0002','f0003'),(4,0,3,0,1)),(('f0002','f0003'),(5,0,3,1,0)),(('f0003','f0003'),(4,0,3,0,0))]
def getprobe(col,Fjets,op):
    return collect(((a,b,d,tuple(j for j in m if j[0]!='f'),()),z) for (a,b,d,m,(g,)),z in col[4].items()
                   if g==op and tuple(j for j in m if j[0]=='f')==Fjets)
print("symbol rows in order LC4(3), box(3), redefs(4), C4(3), aa,bb,ab")
for j,col in enumerate(contact+Bcols+redefs+Qcols+[Taa,Tbb,Tab]):
    a1,a2,a3=[getprobe(col,*item) for item in probe]
    assert a1-a2-a3==(72*q**-4*s**-6 if j in (13,14) else P())
    print(j,a1,a2,a3)
report("Three-row obstruction for every L PASS")
