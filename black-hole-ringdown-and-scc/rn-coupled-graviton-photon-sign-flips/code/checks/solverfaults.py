"""Alter the generators, then compare output to reference intervals on a fresh mode."""
from pathlib import Path
import subprocess as sp,re
from flint import arb,ctx
ctx.prec=512
assert Path.cwd().as_posix().startswith('/tmp/rnpress.')
q='0.93843404816'
def run(what,source,needle,repl):
 file=Path('src',source);original=file.read_text()
 assert original.count(needle)==1
 file.write_text(original.replace(needle,repl))
 try:
  sp.run(['g++','-O3','-std=c++17','src/panels.cpp','-lflint','-o','run'],check=True)
  res=sp.run(['./run',q,'2','2','512','152','96','.0009765625','8','9'],text=True,capture_output=True,check=True)
  v=arb(res.stdout.split(maxsplit=7)[-1].strip())
  ref=arb(Path('data/seriesB/'+q+'-2-2.log').read_text().splitlines()[8].split(maxsplit=7)[-1])
  assert v.is_finite() and v.overlaps(ref)==(what=='control')
  print(what,'overlap' if v.overlaps(ref) else 'REJECT disjoint',v.str(20),flush=True)
 finally:file.write_text(original)
run('control','panels.cpp','guard){','guard){ ')
for name,needle,repl in [
 ('swap channels','type==1?-1:1','type==1?1:-1'),
 ('weaken charge term','type?4:-2','type?3:-2'),
 ('replace inner temperature','z(pi()*sq(m)/d)','z(pi()*sq(p)/d)'),
 ('drop spin coupling','9+4*q*(L-2)','9+4*q*L')]:
 run(name,'modes.hpp',needle,repl)
for name,needle,repl in [
 ('single parity','M.type?R(1):','M.type?R(1)/2:'),
 ('outer area','4*sq(pi()*M.m)','4*sq(pi()*M.p)'),
 ('halve Bose exponent','-2*M.z*w','-M.z*w')]:
 run(name,'panels.cpp',needle,repl)
