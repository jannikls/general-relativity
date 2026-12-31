"""Run compact audit on separate, deliberately invalid copies without a manifest check."""
from pathlib import Path
import tempfile,shutil,hashlib,subprocess,sys,json,io
import numpy as np
for origin in [Path(".")]:
    for case in ['negative count','impossible signs','sample shifted','recommitted labels','forged rank']:
        with tempfile.TemporaryDirectory() as work:
            root=Path(work)/'mutant'
            shutil.copytree(origin,root,ignore=shutil.ignore_patterns("raw","pieces","__pycache__",".venv"))
            r=root/'results'
            if case=='negative count':
                f=r/'GW250114_split_areas.json'
                obj=json.loads(f.read_text())
                value=obj['pyRing']
                value.update(nonincreasing=-1,fraction_nonincreasing=-1/value['pairs'])
            elif case=='impossible signs':
                f=r/'GW250114_parity.json'
                obj=json.loads(f.read_text())
                obj['primary']['sky']['positive_count']=30000
            elif case=='sample shifted':
                f=root/'data/GW150914_trials.csv'
                f.write_text(f.read_text().replace(',1733,1704',',1733,1705',1))
            elif case=='recommitted labels':
                key=r/'blind_GW250114_key.csv'
                d=np.loadtxt(key,delimiter=',',skiprows=1)
                d[0,-1]+=.0001
                header=key.read_text().splitlines()[0]
                np.savetxt(key,d,delimiter=',',header=header,comments='',fmt='%.17g')
                f=r/'blind_GW250114_commit.json'
                obj=json.loads(f.read_text())
                buf=io.BytesIO()
                np.save(buf,d)
                obj['labels']=hashlib.sha256(buf.getvalue()).hexdigest()
            else:
                f=r/'echo_family.json'
                obj=json.loads(f.read_text())
                obj['p']=1.
            if case!='sample shifted': f.write_text(json.dumps(obj))
            status=subprocess.run([sys.executable,'-B','code/verify.py'],cwd=root,capture_output=True,text=True)
            print(origin,case,'exit',status.returncode,status.stderr.splitlines()[-1:] or 'ACCEPTED')
            if status.returncode==0 or 'AssertionError' not in status.stderr:
                raise RuntimeError(case)
