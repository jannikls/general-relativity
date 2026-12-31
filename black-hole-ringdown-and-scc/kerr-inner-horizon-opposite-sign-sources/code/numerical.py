"""Compile concrete source-level faults in separate namespaces. Catch only intended inequalities."""
from pathlib import Path
import subprocess as sp
base=''.join(''.join(x for x in Path(f).read_text().splitlines(True) if not x.startswith(('#include "', '#pragma once'))) for f in [n+'.hpp' for n in 'balls angular radial jobs bands vertical growth angpoly ceiling'.split()]+['src/'+n+'.inc' for n in 'abcd'])
cases=[
('monoreplay','good','','',''),
('monoreplay','radius','2e-8','1e-8','err<'),
('monoreplay','upper','2e21','2e22','err<'),
('monoreplay','high','5e14','5e15','dhi<'),
('monoreplay','bad_node','0.3819263689718102','0.3819263688718102','total>'),
('monoreplay','wrong_scale','decimal("1e12")/15','decimal("1e11")/15','total>'),
('monoreplay','wrong_sign','total-hull','total+hull','r>'),
('soft','goodsoft','','',''),
('soft','twice','4*PI()*k.r*k.h','2*PI()*k.r*k.h','S>'),
('soft','thermal','-K*k.h/(2*PI())','+K*k.h/(2*PI())','S>'),
('soft','missing_mode','int l=2','int l=3','S>'),
('soft','weaken_tail','-B(9)/10','-B(4)/10','tail<')]
body='int main(){flint_set_num_threads(1); for(int b:{256,512}) {bits=b; auto k=spin(B(4)/5);\n'
for file,name,old,new,expected in cases:
 name='mut_'+name
 s=Path('src/'+file+'.cpp').read_text().split('int main()')[0]
 if old:
    assert s.count(old)==1,old
    s=s.replace(old,new)
 base+='\nnamespace '+name+'{\n'+s+'\n}\n'
 call=name+'::replay();' if file=='monoreplay' else 'stringstream log; B S='+name+'::soft(k,log);require(S>decimal("1.79")&&S<decimal("1.80"));'
 body+='try{'+call+('return 2;' if expected else 'cout<<"CONTROL "<<b<<" '+name+'" <<endl;')+'}catch(runtime_error&e){'
 if expected:
    body+='cout<<"REJECT "<<b<<" '+name+' "<<e.what()<<endl; if(string(e.what()).find("'+expected+'")==string::npos)return 3;'
 else: body+='throw;'
 body+='}\n'
Path('mut.cpp').write_text(base+body+'} flint_cleanup_master();}\n')
sp.run('clang++ -O2 -std=c++17 mut.cpp -lflint -lmpfr -lgmp -o mut'.split(),check=True)
sp.run(['./mut'],check=True)
