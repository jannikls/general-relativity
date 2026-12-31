"""Exercise twelve failures in private temporary directories. Run at the package root."""
from pathlib import Path
import tempfile,subprocess,shutil,sys,json
root=Path.cwd()
def run(d,s,opt,expected,label,save=False):
    a=[sys.executable,'-B']+(['-O'] if opt else [])+[s+'.py']
    if s=='improved': a+=['0','132','256','512']
    z=subprocess.run(a,cwd=d,capture_output=True,text=True,timeout=180)
    ok=z.returncode==0
    if ok!=expected or (not ok and 'AssertionError' not in z.stderr):
        print('UNEXPECTED',label,a,z.returncode,z.stderr[-800:],flush=True)
        raise ValueError(s)
    print(label,s,'-O' if opt else 'normal','exit',z.returncode,'lines',len(z.stdout.splitlines()),z.stderr.splitlines()[-1][:95] if z.stderr else '',flush=True)
def alter(p,old,new):
    a=p.read_text()
    if old not in a: raise LookupError(old)
    p.write_text(a.replace(old,new,1))
def fault(d,s):
    if s=='diagnostics': (d/'controls.log').write_text('control error\n')
    elif s=='compare':
        p=d/'runC-improved.jsonl'
        rows=p.read_text().splitlines(); z=json.loads(rows[0]); z['thermal']='1'
        rows[0]=json.dumps(z); p.write_text('\n'.join(rows)+'\n')
    else:
        f,old,new={
          'exact':('exact','-6*w**3*cs[3]-cc','-5*w**3*cs[3]-cc'),
          'bridge':('bridge','2*S+3*beta*De','2*S+2*beta*De'),
          'balls':('balls','JH=w*s','JH=2*w*s'),
          'improved':('stable','<1e-60','<0'),
          'refine':('refine','i=inertia(M,lo)','i=inertia(M,lo)+1')
        }[s]
        alter(d/(f+'.py'),old,new)
scripts=['exact','bridge','balls','diagnostics','compare','improved','refine']
for version in ('code',):
    with tempfile.TemporaryDirectory(dir=root) as temp:
        d=Path(temp)
        for folder,mask in [(version,'*.*'),('certificates','*.jsonl'),('certificates','*.log'),('lean','Mutants.json')]:
            for p in root.glob(folder+'/'+mask): shutil.copy(p,d/p.name)
        for s in scripts:
            for opt in (False,True): run(d,s,opt,True,version)
            with tempfile.TemporaryDirectory(dir=root) as sub:
                w=Path(sub)/'bad';shutil.copytree(d,w)
                fault(w,s)
                for opt in (False,True):
                    run(w,s,opt,False,version+'-fault')
        for label in ('duplicate','m-thermal','invalid-ball','wr-below-one','zero-spans'):
            with tempfile.TemporaryDirectory(dir=root) as sub:
                w=Path(sub)/'bad';shutil.copytree(d,w)
                s='compare'
                p=w/'runC-improved.jsonl'
                if label=='invalid-ball': p=w/'runC-balls.jsonl'
                lines=p.read_text().splitlines()
                if label=='duplicate': lines.append(lines[0])
                elif label=='zero-spans':
                    s='diagnostics'
                    (w/'Mutants.json').write_text('[]')
                    (w/'mutants.log').write_text('')
                else:
                    idx,key,val={'m-thermal':(128,'thermal','1'),'invalid-ball':(0,'transfer','[1 +/- 0.1]'),'wr-below-one':(0,'wr','0.5')}[label]
                    row=json.loads(lines[idx]); row[key]=val; lines[idx]=json.dumps(row)
                p.write_text('\n'.join(lines)+'\n')
                for opt in (False,True): run(w,s,opt,False,version+'-'+label)
print('ALL EXPECTED OUTCOMES')
