from pathlib import Path
import re
def test(b,why):
    if not b: raise RuntimeError(why)
s='\n'.join(Path(x+'.lean').read_text() for x in ('SMProfile','Derivation'))
test(not re.search(r'\b(axiom|admit|sorry|unsafe|native_decide|implemented_by)\b',s),'unsound declaration')
a,b=Path('replay').read_text().split('positive modules checked\n')
names=re.findall(r'^theorem (\w+)',s,re.M)
test(len(names)==len(set(names))==100 and 'version 4.37.1,' in a and not re.search('error:|warning:|sorry',a), 'positive')
seen=re.findall(r"^'SMProfile\.(\w+)' (.*)$",a,re.M)
test(sorted(x for x,y in seen)==sorted(names),'inventory')
axioms=set()
for k,line in seen:
    if line=='does not depend on any axioms':continue
    m=re.fullmatch(r'depends on axioms: \[(.*)\]',line)
    test(m,(k,line))
    axioms.update(m[1].split(', '))
test(axioms <= {'Classical.choice','Quot.sound','propext'},axioms)
print('checked',len(names),'axioms',sorted(axioms))
for file,out,num in [('Mutations',b,34),('Extra',Path('neg').read_text(),10)]:
    rows=[i for i,l in enumerate(Path(file+'.lean').read_text().splitlines(),1) if l.startswith('example ')]
    errors=re.findall(r'^'+file+r'\.lean:(\d+):\d+: error: (.+)',out,re.M)
    test(len(rows)==len(errors)==num,(file,len(errors)))
    for i,(l,m) in enumerate(errors):
        test(rows[i]<=int(l)<(rows+[10000])[i+1] and m.startswith(('unsolved goals','Type mismatch','Tactic '+chr(96)+'decide')), (file,l,m))
    print(file,num,'separate proof failures')
