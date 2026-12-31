"""Generate individual false variants, and check the matching true declarations as controls."""
import re
from pathlib import Path
src={}
audit='import Independent\nimport Isl\nimport Kqa\n'
for file,ns in [('Independent','Cut'),('Kqa','KerrAngleQES'),('Isl','KerrIsland')]:
 s=Path('formal/'+file+'.lean').read_text()
 assert not re.search(r'\b(sorry|admit|axiom|native_decide)\b',s)
 for m in re.finditer(r'^theorem (\w+)\b[\s\S]*?(?=\n(?:/--|theorem |def |end ))',s,re.M):
  name=m[1];src[ns,name]=m[0].strip();audit+='#print axioms '+ns+'.'+name+'\n'
Path('formal/Audit.lean').write_text(audit)
cases={
'Cut':[
('flux_max','b ≤ 0','b < 0'),
('strict_inside','0 < g t','0 ≤ g t'),
('positive_flux','0 < t u','0 > t u'),
('laplace_x','- 2*x*deriv','+ 2*x*deriv'),
('laplace_theta','1-(cos u)^2','1+(cos u)^2'),
('potential','4*(1+s)','3*(1+s)'),
('polar','f b t < 0','f b t > 0'),
('equatorial','f b t < 0','f b t > 0'),
('bracket','neg : f l < 0','neg : f l > 0'),
('boson_strict','0 < v * log','0 > v * log'),
('fermion_strict','0 < v * log','0 > v * log'),
('first_law','(o*m-w)*e','(o*m+w)*e')],
'KerrAngleQES':[
('weak_max','0 < q x','0 ≤ q x'),
('weak_max','0 ≤ g x','0 ≥ g x'),
('kerr_potential_bounds','(1 + 2*w)/4','(1 + 2*w)/3'),
('nested_iff_inside','↔ y < 0','↔ y > 0'),
('qfc_iff_gsl','↔ 0 ≤ T','↔ 0 ≥ T'),
('ordering','G - T < 0','G - T > 0'),
('graviton_polar','≤ 16','≤ 15'),
('protrusion_needs_positive_flux','0 < T x','0 > T x'),
('null_at_first_order','- 2*k','- 3*k'),
('strict_inside','-(g0 / Q)','-(2*g0 / Q)')],
'KerrIsland':[
('kappa_ratio','= rm / rp','= rp / rm'),
('wall_before_scrambling','↔ p * rm < rp','↔ p * rm > rp'),
('clock_spin_two','8 * M ^ 2','9 * M ^ 2'),
('superradiant_occupation','0 < g','0 ≤ g'),
('gap_superradiant','A ≤ 0','A ≥ 0'),
('near_extremal_floor','0 < c','0 ≤ c'),
('gap_amgm','8 * P * H','9 * P * H'),
('one_quantum_kick','2 * M * w ≤ m','2 * M * w ≥ m'),
('riccati_linear','- M ^ 2 * s2','+ M ^ 2 * s2'),
('formal_collision_below_gap','4 * t < p','4 * t ≤ p')]}
preamble='import Independent\nimport Isl\nimport Kqa\nopen Set Filter Topology Real\n'
for mut in [False,True]:
 lines=preamble;index=[]
 for ns,items in cases.items():
  lines+='namespace '+ns+'\n'
  for name,old,new in items:
   tag='test'+str(len(index))
   body=src[ns,name].replace('theorem '+name+' ','theorem '+tag+' ',1)
   decl,proof=body.split(':= by',1)
   assert old in decl,(name,old)
   if mut: decl=decl.replace(old,new,1)
   index.append((len(lines.splitlines())+1,tag,ns,name,old,new))
   lines+=decl+':= by'+proof+'\n'
  lines+='end '+ns+'\n'
 Path('scratch/'+('Mutants' if mut else 'Controls')+'.lean').write_text(lines)
Path('evidence/mutation_map.tsv').write_text(''.join('\t'.join(map(str,item))+'\n' for item in index))
