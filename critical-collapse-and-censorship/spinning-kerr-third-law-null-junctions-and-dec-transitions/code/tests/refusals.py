"""Run in a disposable copy at package root after checking SHA256SUMS."""
import sys, subprocess, pathlib
P=pathlib.Path
mutants = {
'kerr':('assert mul(g,gi)==diag([I]*4)','assert mul(g,gi)==diag([O]*4)'),
'junction':('dual \'+str(n),z)','dual \'+str(n),z+1)'),
'constraints':("check('Gkk',T[1,1]+","check('Gkk',1+T[1,1]+"),
'profile':('462*T*b**19','461*T*b**19'),
'stress':('jump=s.simplify(t2-t1)','jump=s.simplify(t1-t1)'),
'verify':("('Shell','Junction',40)","('Shell','Junction',41)")}
def execute(path,opt=''):
    r=subprocess.run([sys.executable,'-B']+([opt] if opt else [])+[str(path)],capture_output=True,text=True)
    return r.returncode,r.stdout.strip(),r.stderr.strip()
def require(ok,tag):
    if not ok: raise RuntimeError(tag)
for name,(a,b) in mutants.items():
    orig=P('src',name+'.py')
    contents=orig.read_text()
    require(contents.count(a)==1,name)
    path=P('mut_'+name+'.py')
    path.write_text(contents.replace(a,b))
    for op in ('','-O','-OO'):
        code,out,err=execute(path,op)
        print(name,op or 'normal','exit',code,(err or out).splitlines()[-1], 'PASS in stdout:', 'PASS' in out,flush=True)
        require((code==1 and ('RuntimeError' if op else 'AssertionError') in err) ,name+op)
    code,out,err=execute(orig)
    require(code==0 and (name=='verify' or out==P('evidence/'+name+'.txt').read_text().strip()),name+' positive '+err)
    print(name,'normal clean control PASS')
for name,a,b in [('stress','jump=s.simplify(t2-t1)','jump=s.simplify(t1-t2)'),
                 ('junction',"'gradF2-gradF1',N2-N1","'gradF2-gradF1',N1-N2")]:
    path=P('sign_'+name+'.py')
    raw=P('src',name+'.py').read_text()
    require(raw.count(a)==1,name)
    path.write_text(raw.replace(a,b))
    code,out,err=execute(path)
    print('wrong sign',name,'exit',code,(err or out).splitlines()[-1])
    require((code==1 and 'AssertionError' in err),name)
# replace exactly one evidence text temporarily in this scratch copy
for filename,edit in [('junction',lambda s:'FAIL\nPASS\n'),('arb',lambda s:s.replace('minus_m_lower','unrelated_lower')),('lean',lambda s:s.replace('Classical.choice','bogus',1))]:
    fn=P('evidence/'+filename+'.txt')
    raw=fn.read_text()
    try:
        fn.write_text(edit(raw))
        code,out,err=execute('src/verify.py')
        print('log mutation',filename,'exit',code,(err or out).splitlines()[-1])
        require(code==1 and 'Archive mismatch' in err,filename)
    finally:
        fn.write_text(raw)
for name in mutants:
    for op in ('-O','-OO'):
        code,out,err=execute(P('src',name+'.py'),op)
        require(code==1 and 'RuntimeError: Enable assertions' in err, name+' '+op)
        print('unmodified',name,op,'exit',code)
print('PASS 18 corrupt executions, 6 positive controls, 12 optimized refusals, 2 signs, 3 evidence changes')
