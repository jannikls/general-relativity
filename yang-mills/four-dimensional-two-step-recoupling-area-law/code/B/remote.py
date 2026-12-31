import sys,subprocess as sp,shlex,re,os,hashlib,time
from pathlib import Path
def run(host,files,cmd,log,stdin=None,out=None):
 assert host in ['nodeA','nodeB','nodeC','leanhost']
 ssh=['ssh','-o','ServerAliveInterval=20',host]
 root=sp.check_output(ssh+['mktemp -d /tmp/pur2.XXXXXXXXXX'],text=True).strip()
 assert re.fullmatch(r'/tmp/pur2\.[A-Za-z0-9]{10}',root),root
 with open(log,'w',buffering=1) as f:
  print(host,root,file=f)
  try:
   sp.run(['scp','-q',*files,host+':'+root+'/'],check=True)
   h=sp.check_output(ssh+[f'cd {root} && shasum -a 256 *'],text=True)
   for s in files:assert hashlib.sha256(Path(s).read_bytes()).hexdigest()+'  '+Path(s).name in h
   print(h,file=f)
   t=time.monotonic()
   sp.run(ssh+[f'cd {root} && '+cmd],stdin=open(stdin) if stdin else sp.DEVNULL,stdout=open(out,'w') if out else f,stderr=f,check=True)
   print('elapsed',time.monotonic()-t,file=f)
  finally:
   sp.run(ssh+['rm -rf -- '+root+' && test ! -e '+root],check=True)
   print('verified cleanup',root,file=f)
if __name__=='__main__':
 tag=sys.argv[1]
 run('nodeA',['src/mc.cpp'],'(sysctl hw.ncpu; clang++ --version) >&2; clang++ -O3 -std=c++20 -mcpu=native -ffp-contract=fast -pthread mc.cpp -o mc && time ./mc',f'logs/{tag}.log',f'data/{tag}.in',f'data/{tag}.csv')
