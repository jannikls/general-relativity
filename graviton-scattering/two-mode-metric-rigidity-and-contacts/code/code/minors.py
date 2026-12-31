"""Nonzero integer minors for generic, pp, plane and pure hard contacts."""
import json,ast
from pathlib import Path
from sympy import Matrix
data=json.loads(Path('logs/contact.json').read_text())
raw=[]
for key,entry in data.items():
    w,a,b,N=ast.literal_eval(key)
    for name,r in zip(('generic','pp','plane','hard'),entry['ranks']):
        M=Matrix(entry[name+'Rows'])
        if name=='hard' and b:continue
        if not r:
            assert M.rows==0
            continue
        p=M.rref()[1]
        q=M.T.rref()[1]
        A=M.extract(q,p)
        d=A.det()
        assert d and A.shape==(r,r)
        raw.append(f'{name}_{w}_{a}_{b} {r} {d}\n'+'\n'.join(' '.join(map(str,row)) for row in A.tolist()))
Path('logs/contact-minors.txt').write_text(str(len(raw))+'\n'+'\n'.join(raw)+'\n')
