"""Every run in a disposable copy. Only a deliberate guard failure is scored."""
from pathlib import Path
import subprocess as sp,json,shutil,sys,hashlib
def run(root,flag,job):
    a=sp.run([sys.executable,'-B']+flag+['src/'+job+'.py'],cwd=root,capture_output=True,text=True,timeout=60)
    if a.returncode<0:raise RuntimeError('signal')
    return 'ACCEPT' if a.returncode==0 else a.stderr.strip().splitlines()[-1]
def jsonchange(data):
    table=json.loads(data)
    node=table['J']
    if 'energy' in node:node=node['energy']
    next(iter(node.values()))[0][-1]='9876'
    return json.dumps(table).encode()
def finite(data):
    rows=data.splitlines(True); rows[1]=b'42,'+rows[1].split(b',',1)[1]
    return b''.join(rows)
def extra(data):return data+b'\n'
def const(value):return lambda d:value
cases=[
 ('marker','.staged.md',const(b'staged')),
 ('manifest','SHA256SUMS',extra),
 ('readme','README.md',extra),
 ('script','src/frame.py',extra),
 ('cpp','src/ix.cpp',extra),
 ('lean','lean/Kasner.lean',lambda d:d.replace(b'16*z=16*z',b'16*z=17*z') if b'16*z=16*z' in d else d.replace(b'=16*z :=',b'=17*z :=')),
 ('wall','evidence/walls.json',jsonchange),
 ('force','evidence/forces.json',jsonchange),
 ('zero-force','evidence/forces.json',lambda d:d.replace(b'"energy": {',b'"energy": {}, "old": {',1)),
 ('log','evidence/forces.log',const(b'FAIL NEVER PASS\n')),
 ('balls','evidence/linux-b-balls.log',const(b'PASS PASS PASS\n')),
 ('leanfake','evidence/lean.log',const(b'BASELINE 77 theorems PASS\n20 distinct altered claims rejected\n')),
 ('leanax','evidence/lean.log',lambda d:d.replace(b'Quot.sound',b'Custom.hypothesis',1)),
 ('reject','evidence/rejected.log',const(b'')),
 ('mutations','evidence/mutations.diff',extra),
 ('replay','evidence/replay.log',const(b'fake')),
 ('ode','evidence/linux-a/ode.log',const(b'NOT A PASS')),
 ('svg','evidence/turn.svg',const(b'<svg/>')),
 ('finite','evidence/arm64-run/gr.csv',finite),
 ('header','evidence/linux-a/events.csv',lambda d:b'#fake\n'+d.split(b'\n',1)[1]),
 ('nan','evidence/linux-a/turn.csv',lambda d:finite(d).replace(b'42,',b'nan,',1)),
 ('empty','evidence/linux-a/turn.csv',lambda d:d.splitlines(True)[0]),
 ('extra','evidence/unlisted.log',const(b'PASS')),
 ('reseal','evidence/walls.json',jsonchange),
 ('symlink','evidence/signs.log',None)]
direct=[('tensor_identity','walls.json',jsonchange),('balls','walls.json',jsonchange),
        ('forces','walls.json',jsonchange),('signs','forces.json',jsonchange),
        ('compare','gr.csv',finite),('figure','turn.csv',finite),
        ('integrate','ix.so',extra),('turn','forces.json',jsonchange),
        ('raw_turn','ix.so',extra),('crosshost','evidence/arm64-run/gr.csv',finite)]
for src in ('candidate',):
    base=Path('neg-'+src)
    shutil.copytree(src,base)
    work=Path('work-'+src)
    shutil.copytree(base/'src',work/'src')
    for f in ('ix.so','walls.json','forces.json','turn.csv','gr.csv','orJ.csv','orX2.csv','orY2.csv','orQ.csv'):
        shutil.copy('replay/'+f,work/f)
    count=bad=0
    for mode in ('','-O','-OO'):
        flag=mode.split()
        if run(base,flag,'verify')!='ACCEPT':raise RuntimeError('clean rejected')
        for label,name,t in cases:
            f=base/name; old=f.read_bytes() if f.exists() else None
            if t:
                val=t(old or b'')
                if val==old:raise RuntimeError(label)
                f.write_bytes(val)
            else:
                f.unlink();f.symlink_to((Path(src)/name).resolve())
            if label=='reseal':
                m=base/'CONTENTS'; ref=m.read_bytes()
                m.write_bytes(ref.replace(hashlib.sha256(old).hexdigest().encode(),hashlib.sha256(val).hexdigest().encode()))
            r=run(base,flag,'verify')
            print(src,mode or 'normal',label,r,flush=True)
            count+=1;bad+=r=='ACCEPT'
            if src=='candidate' and 'Integrity' not in r:raise RuntimeError(label,r)
            f.unlink()
            if old is not None:f.write_bytes(old)
            if label=='reseal':m.write_bytes(ref)
        for job,name,t in direct:
            cwd=base if job=='crosshost' else work
            f=cwd/name; old=f.read_bytes(); f.write_bytes(t(old))
            r=run(cwd,flag,job)
            print(src,mode or 'normal',job,name,r[:160],flush=True)
            count+=1;bad+=r=='ACCEPT'
            if src=='candidate' and 'Integrity' not in r:raise RuntimeError(job,r)
            f.write_bytes(old)
            if job=='figure':(cwd/'turn.svg').unlink(missing_ok=True)
    print('SUMMARY',src,'cases',count,'false accepts',bad,flush=True)
