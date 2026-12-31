"""Fit two laws at three late samples. Withhold all five earlier positive times."""
import csv
import numpy as np
if not __debug__: raise RuntimeError("Enable assertions")
with open("replay/branches.csv") as f:
    rows=[r for r in csv.DictReader(f) if r["n"]=="3" and float(r["t"])>=12 and r["branch"]!="sc"]
data=np.loadtxt("dictionary.csv",delimiter=",",skiprows=1)
assert len(rows)==32 and np.array_equal(data[:,0],np.arange(12,97,12))
for i,r in enumerate(rows):
    assert float(r["t"])==data[i//4,0] and int(r["branch"])==i%4
Y=np.array([float(r['Tyy']) for r in rows]).reshape(-1,4)
Z=data[:,1:]
contrast=lambda m:m[:,:-1]-m[:,[-1]]
A=contrast(Y)
D=A[-3:]
C=contrast(Z)[-3:]
sv=np.linalg.svd(D,compute_uv=False)
change=np.linalg.norm(C-D,2)
assert sv[-1]>.009 and change<2.e-9
R=np.vstack([np.eye(3),-np.ones(3)])@np.linalg.inv(D)
norm=np.linalg.norm(R,np.inf)
assert 170<norm<171
noise=1e-4*np.sign(R[np.argmax(abs(R).sum(axis=1))])
assert abs(np.abs(R@noise).max()-norm*1e-4)<1e-14
print("singular values",*sv,"change",change,"noise norm",norm)
np.savetxt('contrasts.csv',np.column_stack([data[:,0],Y[:,-1],A]),delimiter=',',
           comments='',header='t,offset,D0,D1,D2')
with open("predictions.csv","w",newline="") as out:
    w=csv.writer(out)
    w.writerow(["order","t","use","target","prediction","error","fit0","fit1","fit2","fit3"])
    for order,p in [("ascending",np.arange(1,5)/10),("descending",np.arange(4,0,-1)/10)]:
        target=np.einsum("ij,j->i",Y,p)
        q=np.linalg.solve(C,target[-3:]-Z[-3:,-1])
        fit=np.r_[q,1-q.sum()]
        pred=np.einsum("ij,j->i",Z,fit)
        print(order,"fit",*fit,"prediction error",max(abs(pred[:5]-target[:5])))
        assert max(abs(fit-p))<5.2e-8 and max(abs(pred-target))<4.2e-9
        for i,(t,b,a) in enumerate(zip(data[:,0],target,pred)):
            w.writerow([order,t,"held" if i<5 else "fit",b,a,a-b,*fit])
print("PASS")
