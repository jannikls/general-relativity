from pathlib import Path
import re
def controls(mods):
 src={m:Path('lean/'+m+'.lean').read_text() for m in mods}
 assert all(not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',s) for s in src.values())
 names=[name for s in src.values() for name in re.findall(r'^theorem (\w+)',s,re.M)]
 assert len(names)==len(set(names))
 Path('lean/Audit.lean').write_text('import Extra\nimport Gen\nimport Recouple\n'+''.join('#print axioms YM.'+n+'\n' for n in names))
 changes=[
 ('added_cells','54300000000','1'),
 ('su3_cells','54300000000','1'),
 ('shared_channel','L+H+2','L+H+1'),
 ('parseval_block','≤ M^2*E','≤ M^2*E/2'),
 ('two_doublings','4*m^3','3*m^3'),
 ('adjoint_minor','(1+h-p^2)^2','(2+h-p^2)^2'),
 ('page_third','z-3*x*y','z-4*x*y'),
 ('page_variance','y-x^2','y-2*x^2'),
 ('fourth_budget','6*(N*E)^2','5*(N*E)^2'),
 ('cubic_budget','c ≤ E*H^2','c ≤ E*H^2/2'),
 ('mass_budget','6/1000','7/1000'),
 ('normalized_field','b ≤ 2*d','b ≤ 3*d'),
 ('cycle_jensen','2*c ≤','1*c ≤'),
 ('extra_rectangles','768*u^6*(3*u^2)','769*u^6*(3*u^2)'),
 ('neutral_fraction','1-q) := by','2-q) := by'),
 ('layer_product','B^s.card','B^(s.card+1)'),
 ('endpoint_transport','4/5*z','3/5*z'),
 ('tail_input','795/1000*y','1/1000*y'),
 ('all_sizes','4/5*z','3/5*z'),
 ('derivative_margin','44 ≤ n','2 ≤ n'),
 ('radius_growth','(k:ℝ)*f N ≤','(k:ℝ)*f N <'),
 ('strict_doubling','2*f N ≤','3*f N ≤'),
 ('rooted','seed ≤ ratio r0','seed ≤ 2*ratio r0'),
 ('seed_trace','start : D ≤ 543','start : D ≤ 560'),
 ('finite_trigger','start : D ≤ 543','start : D ≤ 560'),
 ('revisit_bound','(2/3)^n','(1/3)^n'),
 ('two_blocks','b^2 ≤','b^2/2 ≤'),
 ('charge_from_trial','p/(a+3*p)','p/(a+2*p)'),
 ('sector_cost','(k-1)/(k+1)','(k-1)/(k+2)')]
 def gen(bad):
  out='import Extra\nimport Gen\nimport Recouple\nopen Real Filter Topology\nnoncomputable section\nnamespace YM\nset_option maxHeartbeats 2000000\nset_option maxRecDepth 8192\n'
  starts=[]
  for name,old,new in changes:
   s=next(t for t in src.values() if 'theorem '+name+' ' in t)
   block=s.split('theorem '+name+' ',1)[1].split('\n\n',1)[0].split('\nend YM',1)[0]
   assert old in block,name
   starts.append((name,out.count('\n')+1))
   out+='theorem test_'+name+' '+(block.replace(old,new,1) if bad else block)+'\n\n'
  Path('lean/'+('Mutants' if bad else 'Controls')+'.lean').write_text(out+'end YM\n')
  return starts
 starts=gen(True);assert starts==gen(False)
 return names,starts
def validate(log,names,starts):
 s=Path(log).read_text()
 assert 'sorryAx' not in s and 'verified cleanup' in s
 for n in names:assert "'YM."+n+"' " in s,n
 lines=[int(x) for x in re.findall(r'Mutants.lean:(\d+):\d+: error',s)]
 assert lines
 for j,(n,v) in enumerate(starts):
  w=starts[j+1][1] if j+1<len(starts) else 99999
  assert any(v<=l<w for l in lines),n
 print(len(names),'audited,',len(starts),'mutations rejected')
