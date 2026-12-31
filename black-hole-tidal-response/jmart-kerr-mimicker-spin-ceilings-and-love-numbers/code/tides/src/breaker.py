"""Prepare a clean axiom audit and independent changed statements for a live Lean run."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re,sys
def read(n):return Path(n).read_text()
def save(n,s):Path(n).write_text(s)
data=read("Cert.lean")
names=re.findall(r'^theorem (\w+)',data,re.M)
assert len(set(names))==len(names)>=75
assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b',data)
body=data.split('#print axioms')[0].rstrip()+'\n'
audited=body+''.join('#print axioms Cert.'+n+'\n' for n in names)
if sys.argv[1]=='prepare':
    save('Audit.lean',audited)
    out=body+'\nnamespace Cert\nnoncomputable section\n'
    events=[]
    for m in re.finditer(r'^-- change ([^\n]+?) \| ([^\n]+)\n(theorem (\w+).*?(?=\n\S))',body,re.M|re.S):
        old,new,block,n=m.groups()
        start=out.count('\n')+1
        assert old in block.split(':= by')[0],n
        mutated=block.replace('theorem '+n,'theorem mutant_'+n,1).replace(old,new,1).rstrip()
        assert mutated.split(':= by')[1]==block.rstrip().split(':= by')[1]
        out+=mutated+'\n'
        events.append(f'{start}\t{out.count(chr(10))}\t{n}\t{old}\t{new}')
    save('Mutations.lean',out+'end\nend Cert\n')
    save('changes.tsv','\n'.join(events)+'\n')
    print(len(names),'originals',len(events),'mutants')
else:
    good=read('Audit.log')
    assert 'version 4.37.1' in good and 'error' not in good and 'warning' not in good
    checks=re.findall(r"'Cert\.(\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",good)
    assert sorted(n for n,v in checks)==sorted(names),(len(checks),len(names))
    for n,v in checks:assert not v or set(v.split(', '))<={'propext','Classical.choice','Quot.sound'},(n,v)
    bad=read('Mutations.log')
    err=[(int(l),msg) for l,msg in re.findall(r'^Mutations.lean:(\d+):\d+: error[^:]*: (.*)$',bad,re.M)]
    assert err and 'version 4.37.1' in bad and not re.search('unknown identifier|unexpected token|type mismatch|maximum heartbeats|timeout',bad,re.I)
    print('axioms verified',len(names),'clean declarations')
    count=0
    for line in read('changes.tsv').splitlines():
        start,end,n,old,new=line.split('\t')
        hits=[(i,x) for i,x in err if int(start)<=i<=int(end)]
        assert hits,(line,'survived')
        for pair in hits:err.remove(pair)
        count+=1
        print(n,old,'->',new,'REJECTED',hits[0])
    assert not err and count>=25,err
    print(count,'mutations rejected in their own blocks')
