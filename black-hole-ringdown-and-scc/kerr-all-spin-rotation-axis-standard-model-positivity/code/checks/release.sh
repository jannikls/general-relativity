set -eu
ulimit -v 950000
ulimit -c 0
for tree in patched; do
 mkdir -p "$tree-bin"
 (
 cd "$tree"
 for file in src/*.cpp src/gravity/*.cpp; do
   name=${file##*/}; name=${name%.cpp}
   if [[ $tree = orig && $name != gain && $name != gends && $name != matter ]];then continue;fi
   echo "$tree c++ -O3 -DNDEBUG -std=c++17 $file"
   c++ -O3 -DNDEBUG -std=c++17 -pthread -Isrc "$file" -lflint -lmpfr -lgmp -o "../$tree-bin/$name"
 done
 )
done
python3 -B <<'PY'
if not __debug__: raise SystemExit("Verification requires assertions")
from pathlib import Path
import subprocess as sp
def run(f,args,ok,stdin='',tree='patched'):
 r=sp.run([tree+'-bin/'+f,*map(str,args)],input=stdin,text=True,capture_output=True,timeout=60)
 print(tree,f,args,'rc',r.returncode,r.stderr.splitlines()[-1:] or r.stdout.splitlines()[-1:])
 if (r.returncode==0)!=ok:raise ValueError((tree,f,args,r))
 return r.stdout
for tree in ('patched',):
 run('gain',[128,2],False,'0 1 1 200 8 25 33 100 49906 50514\n',tree)
 run('gain',[256,2],tree=='orig','1 2 bad\n',tree)
 run('gain',[256,2],tree=='orig','',tree)
 run('gends',[128],tree=='orig','',tree)
 run('matter',[256,3],False,'',tree)
for file in sorted(Path('patched-bin').glob('*')):
 run(file.name,[],False)
 run(file.name,[256,0],False) if file.name!='gends' else run('gends',['256oops'],False)
 run(file.name,[128,1],False)
 if file.name in ('rates','ratesb'):
    run(file.name,[256,2,1,1],False)
    run(file.name,[256,2,0,3094],True)
run('gain',[256,2],False,'0 0 1 200 8 25 33 100 49906 50514\n')
run('gain',[256,2],False,'0 1 1 200 8 25 33 100 49906 50514 extra\n')
for b in (256,512):
 p=Path('patched/logs/linuxA')/str(b)
 j=(p/'jobs.txt').read_text().splitlines(True)
 outs=(p/'gain.txt').read_text().splitlines(True)
 data=''.join(j[::154])
 for tree in ('patched',):
    assert run('gain',[b,2],True,data,tree)==''.join(outs[::154])
    assert run('gends',[b],True,'',tree).endswith('PASS\n')
print('RELEASE_OK')
PY
