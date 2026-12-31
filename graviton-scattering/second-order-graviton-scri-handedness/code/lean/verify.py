"""Check original and mutated source hashes, dependencies and error locations. Use --live to recompile."""
import re, subprocess, hashlib
from pathlib import Path
T=Path(__file__).parent.resolve()
import sys
if not __debug__: raise RuntimeError("Enable assertions")
live="--live" in sys.argv
transcript=T/'proofs.log'
if not live:
    blocks=iter(transcript.read_text().split("\n== ")[1:])
def run(code,label):
    digest=hashlib.sha256(code).hexdigest()
    if live:
        print('\n==',label,flush=True)
        print(digest+'  Test.lean',flush=True)
        ver=subprocess.check_output(['lean','--version'],text=True)
        job=subprocess.run(['lean','-j2','--stdin'],input=code,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        out=ver+job.stdout.decode()
        print(out,'exit',job.returncode,flush=True)
        rc=job.returncode
    else:
        text=next(blocks)
        assert text.splitlines()[0]==str(label)
        assert text.splitlines()[1]==digest+'  Test.lean'
        rc=int(re.search(r'^ exit ([0-9]+)$',text,re.M)[1])
        out=text
    assert 'version 4.37.1,' in out and '6be762c4573d467cf3159beda61a8e74cc269a36' in out
    return rc,out
files={}
count=0
for mod,num in [('Handedness',19),('Radial',5)]:
    data=(T/(mod+'.lean')).read_bytes()
    s=data.decode()
    files[mod]=s
    clean=re.sub(r'/\-.*?\-/|--[^\n]*','',s,flags=re.S)
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|implemented_by|extern|opaque|run_tac)\b',clean)
    names=[mod+'.'+n for n in re.findall(r'^theorem (\w+)',clean,re.M)]
    assert len(set(names))==num and names==re.findall('^#print axioms (.*)$',clean,re.M)
    rc,out=run(data,mod)
    assert rc==0 and 'sorry' not in out and 'warning:' not in out
    deps=re.findall(r"'([\w.]+)' depends on axioms: \[(.*?)\]",out)
    assert sorted(names)==sorted(n for n,ax in deps)
    for name,ax in deps:
        assert set(ax.split(', '))<={'propext','Classical.choice','Quot.sound'}
    count+=num
print('VERIFIED',count,'declarations, standard dependencies only',flush=True)
changes=[
('quadrupole','= m/2','= m/3'),
('phase','si x - x*co x = x','si x - x*co x = -x'),
('trig','Real.sin (2*d)','-Real.sin (2*d)'),
('reflection','(r^2+s^2)*co x','(r^2-s^2)*co x'),
('helicity','/4 = flip x','/2 = flip x'),
('scatter','+ si x*U','- si x*U'),
('linear_witness','0 < R*si x','0 > R*si x'),
('circular_excess','0 < R*(2*flip x)','0 > R*(2*flip x)'),
('singleOdd','(-1:ℝ)*k*T','(1:ℝ)*k*T'),
('oddProjection','-(18/25)','(18/25)'),
('mixedObstruction','2 * (1 -','2 * (1 +'),
('wronskian','(B-A)*x*y','(A-B)*x*y'),
('potentials','-6/r^3','-5/r^3'),
('intertwine','B*(v+F*u)','B*(v-F*u)'),
('angular','(-6/35)*','(6/35)*'),
('coefficients','3/350','3/351'),
('ratioAll','-30*Real.sqrt 5*','-31*Real.sqrt 5*'),
('ratio','-30*Real.sqrt 5','-29*Real.sqrt 5'),
('limitWeights','100*(a+h*b)','101*(a+h*b)'),
('derivative','(integrand u y A B x)','(integrand u y B A x)'),
('finiteInterval',' b - bracket',' b + bracket'),
('endpointAlgebra','2*w*(1-r*s) :=','2*w*(1+r*s) :='),
('scatteringIntegral','1-R*S-T*U','1-R*S+T*U'),
('darboux','F x^2+D x-k^2','F x^2-D x-k^2')]
assert len(set(t for t,x,y in changes)) == count == 24
for th,bad,alt in changes:
    src=next(s for s in files.values() if re.search(r'^theorem '+th+r'\b',s,re.M))
    start=re.search(r'^theorem '+th+r'\b',src,re.M).start()
    end=src.index('\n\n',start)
    assert src[start:end].count(bad)==1
    code=src[:start]+src[start:end].replace(bad,alt)+src[end:]
    rc,out=run(code.encode(),(th,bad,alt))
    lines=[int(n) for n in re.findall(r'(?:Test\.lean|<stdin>|stdin):(\d+):\d+: error',out)]
    assert rc==1 and any(src[:start].count('\n')<n<=src[:end].count('\n')+1 for n in lines)
    assert re.search(r'unsolved goals|failed|type mismatch|does not match|could not|did not close|is not positive|not a positivity|expected',out,re.I)
if not live: assert next(blocks,None) is None
print('REJECTED',len(changes),'proof mutations', '(live)' if live else '(recorded)')
