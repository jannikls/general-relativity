"""Runs only in the Lean build directory."""
from pathlib import Path
import re, json, hashlib, subprocess
assert __debug__ and Path.cwd()==Path(__file__).resolve().parent
def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def run(fn,rc):
    p=subprocess.run(['lean','-j2','-DmaxErrors=2000',fn],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    assert p.returncode==rc,(fn,p.stdout[:1500])
    return p.stdout
# First verify that importing the original theorems and renaming all copies
# in one file really does leave each unperturbed proof in working order.
header=['import Rows','import Families','import Toda','namespace Love','open Polynomial',
        'noncomputable section','set_option maxHeartbeats 12000000','set_option maxRecDepth 8192',
        'variable {A : Type} [Ring A]']
footer=['end','end Love']
good=header.copy()
bad=header.copy()
bounds={}
changes={}
for module in ['Scheme','Families','Toda','Rows']:
    s=Path(module+'.lean').read_text()
    for block in re.finditer(r'^theorem (\w+)\b.*?(?=\n(?:theorem |def |end|--|structure |open |abbrev |variable |macro )|\Z)',s,re.S|re.M):
        n=block[1]
        assert n not in bounds
        st,proof=block[0].strip().replace('theorem '+n,'theorem check_'+n,1).split(' := by',1)
        good.extend((st+' := by'+proof).splitlines())
        # Change the rhs or the physical normalization, retaining the original proof.
        if module=='Rows':
            if n in ('reflection_16','reflection_19','matching_16'): new=st+' + 2'
            elif n.startswith('matching_'): new=st.replace('/4 : ℚ','/5 : ℚ')
            elif n.startswith('reflection_'): new=st.replace('/8 : ℚ','/7 : ℚ')
            elif n.startswith('factor_'): new=re.sub('true|false',lambda m:'false' if m[0]=='true' else 'true',st,count=1)
            elif n.startswith('law_'): new=st.replace(')*(',')*(1+(')+')' if ' = (0)*' not in st else st+' + 2'
            elif n.startswith('pp_'): new=st.replace('(-(','(2-(',1)
            else: new=st.replace('((', '((2+',1) if '((' in st else st+' + 2'
        elif module=='Families': new=st.replace('offset l','3 + offset l').replace('diagonal l','3 + diagonal l')
        elif n=='scheme': new=st.replace('/8 *','/9 *')
        elif n=='monodromy': new=st.replace('2*legWeight','3*legWeight')
        elif n=='endpoint': new=st.replace('tp+2*w*f','tp+3*w*f')
        elif n in ('hook','tilted_ms'): new=st.replace('/6-', '/7-').replace('/6)', '/7)')
        elif n=='upper_modes': new=st.replace('jet₃ a k t u =','jet₃ a k t u + 2 =')
        else: new=st+' + 2'
        assert new!=st,n
        lo=len(bad)+1
        bad.extend((new+' := by'+proof).splitlines())
        bounds[n]=[lo,len(bad)]
        changes[n]=new.split(' :')[-1] if module!='Rows' else new
assert len(bounds)==223
for name,lines in [('Control',good),('Stress',bad)]:
    Path(name+'.lean').write_text('\n'.join(lines+footer)+'\n')
assert not run('Control.lean',0)
err=run('Stress.lean',1)
Path('stress.log').write_text(err)
errors={}
for ln,reason in re.findall(r'^Stress.lean:(\d+):\d+: error: (.*)',err,re.M):
    n,=[n for n,(i,j) in bounds.items() if i<=int(ln)<=j]
    errors.setdefault(n,[]).append(reason)
    assert not re.search('unknown|unexpected|invalid|parser|timeout|heartbeat|import|failed to synthesize|ambiguous',reason,re.I),(n,reason)
assert set(bounds)==set(errors),set(bounds)-set(errors)
print(json.dumps(dict(control=digest('Control.lean'),mutations=digest('Stress.lean'),errors=errors)))
