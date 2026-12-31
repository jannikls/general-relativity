import os,re,subprocess,pathlib
def invoke(s):
    pathlib.Path('Ref.lean').write_text(s+'\n')
    return subprocess.run([os.environ['LEAN'],'-j1','-DwarningAsError=true','Ref.lean'],capture_output=True,text=True,timeout=240)
for f,ns,n in [('Propagation','GW',36),('Certificates','GW.Cert',239)]:
    s=pathlib.Path(f+'.lean').read_text()
    if re.search(r'\b(axiom|admit|sorry|unsafe|extern|native_decide|implemented_by|opaque)\b',s): raise ValueError(f)
    names=[ns+'.'+x for x in re.findall(r'^theorem (\w+)',s,re.M)]
    if len(set(names))!=n or len(names)!=n: raise ValueError(names)
    p=invoke(s+'\n'+'\n'.join('#print axioms '+x for x in names))
    print(p.stdout,p.stderr)
    p.check_returncode()
    for x in names:
        m=re.search(r"^'"+re.escape(x)+r"' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])$",p.stdout,re.M)
        if not m or (m[1] and (n==239 or set(m[1].split(', '))-{'propext','Quot.sound','Classical.choice'})): raise ValueError(x)
    print('INDEPENDENT PASS',f,n)
    muts=[(' ^ 4 * (',' ^ 5 * (')] if n==239 else [
        ('a/(2*N)*(1-exp','a/N*(1-exp'),('bump A K T T = 0','bump A K T T = 1'),
        ('2*n*(b-1)*exp (-n*x) / xi','3*n*(b-1)*exp (-n*x) / xi'),
        ('(1+α*y/2)/r -','(1+α*y)/r -'),('= N*(d/σ)^2','= N^2*(d/σ)^2')]
    for a,b in muts:
        if a not in s: raise ValueError(a)
        p=invoke(s.replace(a,b,1))
        out=p.stdout+p.stderr
        print(a,'->',b,'exit',p.returncode,out[:1200])
        if p.returncode!=1 or 'error:' not in out or re.search('unknown module|timeout|unexpected token|unknown identifier',out): raise ValueError(a)
        print('independent REJECT',a)
