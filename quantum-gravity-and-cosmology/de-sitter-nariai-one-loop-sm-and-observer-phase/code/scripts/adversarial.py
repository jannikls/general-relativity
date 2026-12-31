"""Exercise the numerical checks on valid and deliberately corrupted inputs."""
import sys,subprocess,shutil,hashlib
from pathlib import Path
here=Path.cwd()
src=here/'src'
ev=here/'reference'
logs=here/'certificates'
work=here/'adversarial'
work.mkdir()
def require(cond,tag):
    if not cond: raise RuntimeError(tag)
def execute(label,script,wd,*args,reject=False,marker=None):
    cmd=[sys.executable,*flags,str(script),*args]
    p=subprocess.run(cmd,cwd=wd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=100)
    print('optimized' if flags else 'ordinary',label.replace('\n',' ').strip(), 'exit',p.returncode)
    if reject:
        require(p.returncode==1 and ('AssertionError' in p.stderr or 'ValueError' in p.stderr or
                ('missing sources'==label and 'FileNotFoundError' in p.stderr)),(cmd,p.stderr))
    else:
        require(p.returncode==0 and (marker is None or marker in p.stdout),(cmd,p.stderr))
    return p.stdout
def damage(name,s,old,new):
    require(s.count(old)==1,old)
    (work/name).write_text(s.replace(old,new))
for flags in [[],['-O']]:
    for d in (ev,logs):
        actual=execute('comparison '+d.name,src/'compare.py',d,marker='PASS common enclosures 79')
        require(actual.splitlines()[6:]==(logs/'rounding.txt').read_text().splitlines(),'compare')
    for row in (ev/'sources.sha256').read_text().splitlines():
        digest,name=row.split()
        if '/' in name and name.startswith(('2605.03015v3/', '2504.00920v2/')):
            path=Path(name.replace('v3/','/').replace('v2/','/'))
            require(hashlib.sha256(path.read_bytes()).hexdigest()==digest,name)
    block=Path('2605.03015/Arxiv_V2.tex').read_bytes().splitlines(keepends=True)[698:708]
    require(hashlib.sha256(b''.join(block)).hexdigest()==(ev/'projection.digest').read_text().strip(),'projection')
    index=execute('complete TeX index',src/'index.py',here)
    require(hashlib.sha256(index.encode()).hexdigest()==(ev/'index.digest').read_text().strip() and len(index.splitlines())==377,'377')
    print('MATCH displays',len(index.splitlines()))
    execute('projection selection',src/'index.py',here,'Arxiv_V2','699','708',marker='699 ')
    execute('missing sources',src/'index.py',work,reject=True)
    res=execute('residuals',src/'residuals.py',here)
    require(res==(ev/'residuals.log').read_text(),'residuals')
    vw=''
    for bits in ['256','512']:
        vw+=execute('Volkov '+bits,src/'volkov.py',here,bits)
        rows=execute('balls '+bits,src/'balls.py',here,bits,marker='PASS seconds')
        require(rows.splitlines()[:-1]==(logs/('alpha-'+bits+'.log')).read_text().splitlines()[:-1],bits)
    require(vw==(ev/'volkov.log').read_text(),'Volkov')
    for fault in ['consistent deletion','consistent rename','duplicate','bad radius','bad precision','disjoint','bad trailer','all straddle']:
        for path in logs.glob('*.log'):
            t=path.read_text()
            ball=next(l for l in t.splitlines() if l.startswith('BALL I.gv '))
            if fault=='consistent deletion': t=t.replace(ball+'\n','')
            if fault=='consistent rename': t=t.replace('BALL I.gv ','BALL I.fake ')
            if fault=='all straddle': t=t.replace(ball,'BALL I.gv [1.'+'0'*42+'5 +/- 1e-50]')
            if path.name=='gamma-256.log':
                if fault=='duplicate': t=t.replace(ball,ball+'\n'+ball)
                if fault=='bad radius': t=t.replace(ball,'BALL I.gv [16 +/- -1e-51]')
                if fault=='bad precision': t=t.replace(' J 256 ',' J 512 ')
                if fault=='disjoint': t=t.replace(ball,ball.replace('16.554','17.554'))
                if fault=='bad trailer': t=t.replace('PASS seconds','FAIL seconds')
            (work/path.name).write_text(t)
        execute(fault,src/'compare.py',work,reject=True,marker='PASS common enclosures')
    for name in ('balls.py','volkov.py','residuals.py'): shutil.copyfile(src/name,work/name)
    def mutant(name,old,new,*args):
        damage(name,(src/name).read_text(),old,new)
        execute('mutant '+old,work/name,work,*args,reject=True)
        shutil.copyfile(src/name,work/name)
    mutant('balls.py','extra=-2*pi*pi','extra=-1*pi*pi','256')
    mutant('balls.py','x=A(x)\n','x=A(x)+A(0,1)\n','256')
    mutant('volkov.py',"check(zeta['S.g'][1],","check(1+zeta['S.g'][1],",'256')
    mutant('residuals.py','+z/18)','+z/19)')
    mutant('residuals.py','-24*L+23','-24*L+24')
    mutant('residuals.py','C2+2*L+13','C2+2*L+14')
print('PASS 15 faults rejected in each mode')
