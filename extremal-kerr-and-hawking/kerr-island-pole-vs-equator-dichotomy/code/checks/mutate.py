"""Test real solver guardrails and semantic checks in copies of the archive."""
import subprocess,sys,os
from pathlib import Path
src=Path('evidence/sources.txt').read_text()
def execute(input,expect=None,exe='./response'):
    p=subprocess.run([exe,'256','1'],input=input,text=True,capture_output=True)
    if expect:
        print(expect, 'exit',p.returncode,p.stderr.strip())
        assert p.returncode!=0 and 'FAIL '+expect in p.stderr
    else:
        assert p.returncode==0,p.stderr
        print('control',exe,'rows',len(p.stdout.splitlines()))
def change(f,k,a):
    out=[]
    for row in src.splitlines():
        v=row.split()
        if v[:2]==[f,k] and (a is None or v[2]==a):
            for i in range(3,len(v)):
                v[i]=v[i][1:] if v[i][0]=='-' else '-'+v[i]
        out.append(' '.join(v))
    return '\n'.join(out)+'\n'
execute(src)
execute(change('pg','D','0.872700'),'mixed signs')
execute(change('scalar','D','0.872700'),'disputed window')
execute(change('grav','QA',None),'positive spin slope')
execute(change('photon','HE',None),'positive spin slope')
execute(change('light','Q','0.900000'),'Q outside')
rates=Path('evidence/rates.txt').read_text()
execute(rates+src,None,'./transfer')
execute(rates+change('pg','Q','0.872700'),'reverse order','./transfer')
# Make the angular flux coefficient wrong in the executable itself.
execute(src,'positive spin slope','./reversed')
def verify(should):
    p=subprocess.run([sys.executable,'src/verify.py'],capture_output=True,text=True,cwd='bundle')
    print('archive validator', 'accepted' if p.returncode==0 else 'rejected',p.stderr.splitlines()[-2:-1])
    assert (p.returncode==0)==should,p.stderr
base=Path('bundle')
verify(True)
target=base/'evidence/numeric.csv'
s=target.read_text();target.write_text(s.replace('0.854555297','0.654555297'))
print('sealed single-file corruption')
verify(False)
target.write_text(s)
(base/'SHA256SUMS').unlink() # isolate replay-time semantic checks
verify(True)
for attack in ['reverse grav QA','erase scalar central','inflate node count','sign flip','duplicate contact']:
    originals={}
    for path in (base/'evidence').iterdir():
        if path.suffix not in ['.256','.512']:continue
        s=path.read_text()
        lines=s.splitlines()
        for i,v in enumerate(lines):
            w=v.split('\t')
            if attack=='reverse grav QA' and w[0]=='grav QA':
                w[1],w[4]=w[4],w[1]
            if attack=='duplicate contact' and w[0]=='grav QA':w[0]='pg QA'
            if attack=='erase scalar central' and w[0].startswith('H 0.9488 scalar '):w[0]=w[0].replace('scalar','photon')
            if attack=='inflate node count' and w[0].startswith('A 0.8727 '):w[0]=w[0].replace('6216','7216')
            if attack=='sign flip' and w[0].startswith('D 0.855 grav '):w[2]='[-'+w[2][1:]
            lines[i]='\t'.join(w)
        t=''.join(v+'\n' for v in lines)
        if s!=t:
            originals[path]=s;path.write_text(t)
    print('unsealed synchronized',attack,len(originals))
    assert len(originals)==6
    verify(False)
    for path,s in originals.items():path.write_text(s)
