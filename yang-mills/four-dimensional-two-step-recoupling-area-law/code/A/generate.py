from remote import run
from pathlib import Path
import gzip,base64,hashlib
files=[*Path('vertex/engine').glob('*.cpp'),*Path('vertex/engine').glob('*.hpp'),*Path('src').glob('[cp][oa][lt].hpp'),Path('vertex/node.sh')]+[Path('vertex/nodes',p) for p in ['max5','max7','s6','2430/high','2430/r5','2430/r7','2430/crude.txt']]
run('nodeA',list(map(str,files)),'(clang++ --version; /usr/bin/time -l bash node.sh)','logs/vertex.log')
for row in Path('logs/vertex.log').read_text().splitlines():
 if not row.startswith('artifact '):continue
 _,n,h,z=row.split()
 assert n in ['T2.txt','sums2.txt','O0.txt','O1.txt','O2.txt','c4.txt']
 raw=gzip.decompress(base64.b64decode(z));assert hashlib.sha256(raw).hexdigest()==h
 Path('data','2430-'+n).write_bytes(raw)
