"""Export only fixed representation and choice of Laurent primitives. Neither system nor solve called."""
if not __debug__: raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys,json
sys.path.insert(0,'sectors/scripts/input')
import twoc_sysg as M
def mat(A):return [[str(A[i,j]) for j in range(7)] for i in range(7)]
data=dict(basis=list(map(mat,M.g2.Bas)),plus=list(map(mat,M.Pp)),gauge=list(map(mat,M.g0)),
          particular={name+'_'+op:[[i,j,str(c)] for (i,j),c in p.items()] for (name,op),p in M.Gs.items()})
for k in ['v','fb','Fm','hp','hB']:data[k]=mat(getattr(M,k))
print(json.dumps(data,sort_keys=True,indent=1))
