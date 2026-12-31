def reps(N,P):
    """per class lists; class 2 of SU(3) is the conjugate of class 1 in the same order"""
    if N==2: return [[(k,) for k in range(0,P+1) if k%2==c] for c in range(2)]
    key=lambda r:(r[0]+r[1],r)
    c0=sorted([(p,q) for p in range(P+1) for q in range(P+1-p) if (p-q)%3==0],key=key)
    c1=sorted([(p,q) for p in range(P+1) for q in range(P+1-p) if (p-q)%3==1],key=key)
    return [c0,c1,[(q,p) for p,q in c1]]
dim=lambda r: r[0]+1 if len(r)==1 else (r[0]+1)*(r[1]+1)*(r[0]+r[1]+2)//2
cls=lambda N,r: r[0]%2 if N==2 else (r[0]-r[1])%3
