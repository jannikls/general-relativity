import json,base64,gzip,pathlib
lines=pathlib.Path('../logs/replay.layer').read_text().splitlines()
assert lines[-1].startswith('cleaned nodeC')
for line in lines:
 if line.startswith('data '):
  _,n,z=line.split(); assert '/' not in n
  if n.startswith('z442_'):continue
  x=json.loads(gzip.decompress(base64.b64decode(z)));x.pop('time',None)
  pathlib.Path('inputs',n).write_text(json.dumps(x,sort_keys=True,allow_nan=False)+'\n')
