"""Remote driver. Reuse imported dependencies, recompile the audited source and every control."""
import hashlib, re, subprocess, pathlib, ast
p=pathlib.Path
s=p('NHKN.lean').read_text()
assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|sorryAx)\b',s)
print('SOURCE',hashlib.sha256(s.encode()).hexdigest(),flush=True)
cases=ast.literal_eval(next(x.value for x in ast.parse(p('mutations.py').read_text()).body if isinstance(x,ast.Assign) and x.targets[0].id=='cases'))
cases.extend([
 ('kernel_cont','Continuous (kernel s)','Continuous (fun x : ℝ => kernel s x / x)'),
 ('integral_cont','Continuous I','Continuous (fun s : ℝ => I s / s)'),
 ('integral_pos','0 < I s','0 > I s'),
 ('integral_anti','I t ≤ I s','I s ≤ I t'),
 ('rotating_cont','Continuous rotating','Continuous (fun s : ℝ => rotating s / s)'),
 ('integral_zero','I 0 = 2','I 0 = 1'),
 ('unique_zero','rotating s = 0','rotating s = 1'),
 ('cancellation','P.det*G.det^2','P.det*G.det^3')])
assert sorted(x[0] for x in cases)==sorted(re.findall('^theorem (\\w+)',s,re.M))
prefix='import NHKN\nopen Set Filter Topology NHKN Matrix\nset_option maxHeartbeats 800000\n'
def make(name,a,b,bad):
    i=s.index('theorem '+name+' ')
    piece=s[i:s.index('\n\n',i)]
    assert piece.index(a) < piece.index(':= by'), name
    return (piece.replace(a,b,1) if bad else piece).replace('theorem '+name,'theorem test_'+name)+'\n'
p('Good.lean').write_text(prefix+''.join(make(*c,False) for c in cases))
subprocess.run(['lean','-j2','Good.lean'],check=True)
print('CONTROLS',len(cases),flush=True)
for case in cases:
    src=prefix+make(*case,True)
    p('Bad.lean').write_text(src)
    q=subprocess.run(['lean','-j2','Bad.lean'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180)
    m=re.search(r'^Bad.lean:(\d+):\d+: error.*',q.stdout,re.M)
    if q.returncode!=1 or not m or int(m[1])<src[:src.index(':= by')].count('\n')+1 or re.search('unknown (identifier|constant|module)|unexpected token|maximum heartbeats|stack overflow|interrupted|ambiguous',q.stdout,re.I):
        raise SystemExit(str(case)+'\n'+q.stdout)
    print('REJECT',case[0],repr(case[1:]),m[0],flush=True)
print('REJECTED 28/28')
