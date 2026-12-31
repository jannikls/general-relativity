import json
from pathlib import Path
if not (not Path("controls.log").read_text().strip()):
    raise AssertionError('not Path("controls.log").read_text().strip()')
spans=json.load(open("Mutants.json"))
msgs=[json.loads(line) for line in open("mutants.log")]
errors=[m for m in msgs if m["severity"]=="error"]
if not (all(m["fileName"]=="Mutants.lean" for m in errors)):
    raise AssertionError('all(m["fileName"]=="Mutants.lean" for m in errors)')
if not (len(spans)==len(errors)==40):
    raise AssertionError((len(spans),len(errors)))
if not (len({r[0] for r in spans})==40):
    raise AssertionError('len({r[0] for r in spans})==40')
if not (all(a[2]<b[1] for a,b in zip(spans,spans[1:]))):
    raise AssertionError('all(a[2]<b[1] for a,b in zip(spans,spans[1:]))')
covered=0
for name,lo,hi,old,new in spans:
    group=[m for m in errors if lo<=m['pos']['line']<=hi]
    if not (len(group)==1):
        raise AssertionError((name,lo,hi))
    for m in group:
        if not (not any(w in m['data'].lower() for w in ['unknown identifier','unexpected token','timeout','maximum recursion','failed to synthesize'])):
            raise AssertionError("not any(w in m['data'].lower() for w in ['unknown identifier','unexpected token','timeout','maximum recursion','failed to synthesize'])")
    print(f"{lo:3}-{hi:3} {name:20} {old!r} -> {new!r}   {group[0]['data'].splitlines()[0][:64]}")
    covered+=len(group)
if not (covered==len(errors)):
    raise AssertionError('covered==len(errors)')
print(len(spans),'rejected of',len(spans),';',covered,'errors in scope')
