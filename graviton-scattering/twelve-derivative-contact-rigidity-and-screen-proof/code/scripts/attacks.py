if not __debug__: raise SystemExit("Verification requires assertions.")
from pathlib import Path
import subprocess as sp,sys
if sys.argv[1:] != ["fixed"] or not Path(".negative-copy").is_file():
    raise SystemExit("Use bash replay.sh negative to test a disposable copy.")
def trial(label,cmd):
    p=sp.run(cmd,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
    print(label,'ACCEPT' if p.returncode==0 else 'reject',p.returncode,p.stdout.splitlines()[-1][:125] if p.stdout else '',flush=True)
    if p.returncode<0 or (sys.argv[1]=='fixed' and p.returncode==0):
        raise RuntimeError(label)
f=Path('evidence/minors.txt')
r=f.read_text().splitlines(True)
s=0; rec=[]
while s<len(r):
    n=int(r[s].split()[1])
    rec.append(r[s:s+n+1]); s+=n+1
def attempt(name,lines):
    Path('changed').write_text(''.join(lines))
    trial(name,['./certify','changed'])
attempt('last row missing',r[:-1])
attempt('internal row missing',r[:1]+r[2:])
attempt('whole record missing',r[len(rec[0]):])
attempt('missing record replaced by duplicate',rec[1]+r[len(rec[0]):])
attempt('label changed',['mislabel '+r[0].split(' ',1)[1]]+r[1:])
attempt('trailing token',r+['UNREAD\n'])
attempt('two matrix rows joined',r[:17]+[r[17].strip()+' '+r[18]]+r[19:])
for i in [0,max(range(len(r)),key=lambda i:len(r[i].split()[2]) if '_' in r[i].split()[0] else 0)]:
    k,n,det=r[i].split()
    for delta in [1,-1,-2*int(det)]:
        attempt(k+' '+(str(delta) if abs(delta)==1 else 'sign flip'),r[:i]+[f'{k} {n} {int(det)+delta}\n']+r[i+1:])
attempt('unit matrix entry change',[r[0],str(int(r[1])+1)+'\n']+r[2:])
# Use a bad cross-file record, then a forged contact determinant source.
f.write_text(''.join(rec[1]+r[len(rec[0]):]))
for opt in ([],['-O'],['-OO']):
    trial('records duplicate '+str(opt),[sys.executable,*opt,'code/records.py'])
f.write_text(''.join(r))
import json
p=Path('evidence/block_8_4_0.json')
z=json.loads(p.read_text())
z['independent'][2][0][z['independent'][1][0]]+=1
p.write_text(json.dumps(z))
for opt in ([],['-O']):
    trial('check unit pivot '+str(opt),[sys.executable,*opt,'code/check.py'])
for name in 'contacts volumes frames flux'.split():
    trial(name+' optimized mode',[sys.executable,'-O','code/'+name+'.py'])
# Include a zero-cofactor position: vol_0 first entry is proportional
# to the soft row (4,0,0,0), so even exact determinant equality is blind.
k=next(j for j,x in enumerate(r) if x.startswith('vol_0 '))+1
attempt('unit change with zero cofactor',r[:k]+['-71 3 0 0\n']+r[k+1:])
if sys.argv[1]=='fixed':
    for opt in ('-O','-OO'):
        for name in ('records','contacts','check','volumes','flux','frames'):
            trial(name+opt,[sys.executable,opt,'code/'+name+'.py'])
    for j,x in enumerate(r):
        if '_' not in x.split()[0]:continue
        name,n,d=x.split()
        Path('changed').write_text(''.join(r[:j]+[f'{name} {n} {int(d)+1}\n']+r[j+1:]))
        if sp.run(['./certify','changed'],stdout=sp.DEVNULL,stderr=sp.DEVNULL).returncode!=1: raise RuntimeError(name)
    print('all 118 individual +1 reference mutations rejected')
