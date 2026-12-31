from pathlib import Path
src=Path('Proof.lean').read_text()
cases=[
('schwarz','gamma 1 = Real.pi','gamma 1 = 2*Real.pi'),
('optimizer','(x-t)^2*(2*x+t)','(x-t)^2*(2*x-t)'),
('shell','4*(1-e)-(x+1)*(x-2)^2 := by ring','4*(1-e)+(x+1)*(x-2)^2 := by ring'),
('polar','(hr : 2 < r)','(hr : 1 < r)'),
('hayward','< 6*t/(1+t)','< 5*t/(1+t)'),
('RN','2*t < 21/10','4*t < 1/10'),
('separation','1-U ≤ 21/10','1-U ≤ 3'),
('envelope','y x e ≤ (3*t+2)','y x e ≤ (3*t+1)'),
('finite','(hv : u ≠ v)','(hv : u = v)')]
for name,a,b in cases:
 a_count=src.count(a); assert a_count>0,a
 print('mutating',name,a,'=>',b,flush=True)
 Path('Bad'+name+'.lean').write_text(src.replace(a,b,1))
