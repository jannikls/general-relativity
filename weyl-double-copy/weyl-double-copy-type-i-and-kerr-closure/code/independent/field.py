"""Reinterpret the 49 elementary statements as polynomial implications over Q.
This program uses no Lean proof terms. Run remotely with SymPy.
"""
import re, sympy as s
from pathlib import Path
src=Path('Checks.lean').read_text()
props=re.findall(r'^theorem (\w+) \((.*?) : F\)(.*?) :=',src,re.S|re.M)
assert len(props)==49
for name,args,rest in props:
 symbols=s.symbols(args,seq=True)
 d=dict(zip(args.split(),symbols))
 def parse(text):
    if name in ['alt','swap','shift','doubleScale','cross','collinear','plucker','pencil']:
        atom=r'(\([^()]+\)|[A-Za-z]+)'
        text=re.sub('w '+(' '.join([atom]*4)),r'((\1)*(\4)-(\2)*(\3))',text)
    assert re.fullmatch(r'[-+\sA-Za-z0-9*/^()]+',text)
    return s.sympify(text,locals=d,rational=True)
 hyps=re.findall(r'\(\w+ : (.*?)\)(?= \(| :)',rest)
 statement=rest.rsplit(' :',1)[-1].strip()
 clauses=statement.split('→')
 hyps+=clauses[:-1]
 goal=clauses[-1]
 ideal=[]; vars=list(symbols)
 def add(text,negate):
    t=text.strip()
    if t=='False':assert negate;return
    if name=='kerrD' and t.startswith('(') and t.endswith(')'):t=t[1:-1]
    l,r=re.split('[≠=]',t)
    a,b=s.fraction(s.cancel(parse(l)-parse(r)))
    if b!=1:
        assert name in ['collinear','bianchi0','middle'] and (not b.free_symbols or b==d['a'])
    if ('≠' in t)^negate:
        y=s.Dummy()
        vars.append(y)
        ideal.append(a*y-1)
    else:ideal.append(a)
 for t in hyps:add(t,False)
 add(goal,True)
 b=s.groebner(ideal,*vars,domain=s.QQ)
 assert list(b)==[1],(name,ideal,b)
 print(name,'hypotheses and negated conclusion give 1')
