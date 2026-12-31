"""From this directory, in a Lean 4.37.1 environment with Mathlib on LEAN_PATH."""
from pathlib import Path
import tempfile,hashlib,subprocess,re
assert __debug__
version=subprocess.check_output(['lean','--version'],text=True).strip()
assert 'version 4.37.1,' in version
print(version)
edits={'Focus':[('exp (-k*v)','exp (k*v)'),('2 * (p^2 + q^2)','4 * (p^2 + q^2)'),('289/50','0'),('35/1000','36/1000'),('1/1000000 := by','1/100000000 := by')],
'Kerr':[('B-y','B+y'),('A-y','A+y'),('1+B+y','B+y'),('0 < |p| * (g','0 > |p| * (g'),('2*c*R*a*b','3*c*R*a*b'),('^2-8-4*a*w','^2-7-4*a*w'),('1.94017','1.94018'),('1.94017','1.94117'),('0.366973','0.366974'),('0.328067','0.328068'),('0.310183','0.310184'),('t / (k*|V|)','t / (-k*|V|)')]}
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for name,ns,count in [('Focus','Focus',19),('Kerr','Audit',14)]:
    path=Path(name+'.lean')
    s=path.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|opaque|extern)\b',s)
    th=list(re.finditer(r'^theorem (\w+)',s,re.M))
    assert len(th)==len(set(t[1] for t in th))==count
    print(digest(path),path)
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        obj=Path(tmp)/(name+'.olean')
        c=subprocess.run(['lean','-j2','-o',str(obj),str(path)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240)
        print(c.stdout,end='')
        assert not c.returncode and c.stdout.splitlines()==[f"'{ns}.{t[1]}' depends on axioms: [propext, Classical.choice, Quot.sound]" for t in th]
        print(digest(obj),obj.name)
        for old,new in edits[name]:
            pos=s.index(old)
            index=max(i for i,t in enumerate(th) if t.start()<=pos)
            start=s[:th[index].start()].count('\n')+1
            end=s[:th[index+1].start()].count('\n') if index+1<len(th) else len(s.splitlines())
            mutant=Path(tmp)/'Test.lean'
            mutant.write_text(s.replace(old,new,1))
            p=subprocess.run(['lean','-j2',str(mutant)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=240)
            errors=re.findall(r'Test.lean:(\d+):\d+: error:([^\n]*)',p.stdout)
            assert p.returncode==1 and any(start<=int(k)<=end for k,e in errors),(old,p.stdout)
            print('REJECT',name,th[index][1],old,'=>',new,errors[0])
print('PASS 33 proofs and 17 rejected mutations')
