from pathlib import Path
import re
pairs=[
('sum = 0','sum = -1'),('sum = 0','sum = 2'),('= 9 * Q','= 10 * Q'),('= -3/4','= -1/4'),
('Q ≤ 2 * ε','Q < 2 * ε'),('≤ Q + 1','≤ Q + 2'),('-(8 * a)','-(7 * a)'),('4 * a - 3 * b < 0','4 * a - 3 * b < -9*a'),
('K₁ + 4 * K₂','K₁ + 2 * K₂'),(' ≤ C * y',' < C * y'),('= -(A ^ 2','= (A ^ 2'),('↔ h < A / 2','↔ h ≤ A / 2'),
('↔ h < A','↔ h < 2*A'),('1 = 1','1 = -1'),('0 = 0','0 = 2'),('≤ 2 * t','< 2 * t'),('4/13','3/13'),('32 * χ','16 * χ'),
('s^2) ≤ 1','s^2) < 1'),('≥ a*b','≥ 2*a*b'),('≤ q :=','≤ q+1 :='),('+ 1/2','+ 1'),('e = 0 ∧','e = 2 ∧'),
('t < 0','t < -1'),('I < 0','I < -1'),('s ≤ 2','s ≤ 3'),('16*n ≤ D','17*n ≤ D'),('n = 0 :=','n < 0 :='),
('1024','512'),('3*H','H')]
s=Path('Upstream.lean').read_text()+Path('Extension.lean').read_text().replace('import Mathlib','')
items=list(re.finditer(r'^theorem (\w+).*?:= by',s,re.M|re.S))
assert len(items)==len(pairs)==30
for m,(a,b) in reversed(list(zip(items,pairs))):
 assert a in m[0],(a,m[1])
 s=s[:m.start()]+m[0].replace(a,b,1)+s[m.end():]
print(re.sub(r'^#print.*$','',s,flags=re.M))
