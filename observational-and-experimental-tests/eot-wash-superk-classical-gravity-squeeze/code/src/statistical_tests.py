from pathlib import Path
import tempfile,subprocess as sp,shutil,csv,os,sys
def mutate(table,name):
 rows=[r[:] for r in table]
 i=next(i for i,r in enumerate(rows) if r[:3]==['G','all','39'])
 r=rows[i];n,h,k=map(int,r[4:7])
 if name=='CLs as pR':r[9]=r[8]
 elif name=='opposite denominator':r[9]=str(k/(n-h))
 elif name=='swapped hits':r[5],r[6]=r[6],r[5]
 elif name=='one lost Newton hit':r[5]=str(h-1)
 elif name=='wrong torque contrast':r[3]=str(float(r[3])+.5)
 elif name=='normalized qobs at unsampled likelihood R':
  next(x for x in rows if x[:3]==['E','normalized','35'])[3]='1.0'
 elif name=='lost refit':r[-1]=str(4*n-1)
 elif name=='duplicate row':rows[i]=rows[i-1][:]
 elif name=='negative slow exits':r[-2]='-1'
 elif name=='short simulation':r[4]=str(n//2)
 elif name=='renamed kernel':r[0]='N'
 elif name=='reversed grid':rows[i],rows[i+1]=rows[i+1],rows[i]
 elif name=='lost row':del rows[i]
 elif name=='coherent alternate count':
  r[6]=str(k+1);r[8]=str((k+1)/n);r[9]=str((k+1)/h)
 elif name!='original':raise RuntimeError(name)
 return rows
if __name__=='__main__':
 root=Path.cwd()
 (root/'.work').mkdir(exist_ok=True)
 assert len(sys.argv)==2 and sys.argv[1] in ('sealed','arithmetic')
 src=root
 with tempfile.TemporaryDirectory(dir=root/'.work') as folder:
  work=Path(folder)/'variant'
  shutil.copytree(src,work,ignore=shutil.ignore_patterns('.work','.git','__pycache__'))
  p=work/'results/toys.csv'; table=list(csv.reader(p.open()))
  for name in ['original','CLs as pR','opposite denominator','swapped hits','one lost Newton hit','wrong torque contrast','normalized qobs at unsampled likelihood R','lost refit','duplicate row','negative slow exits','short simulation','renamed kernel','reversed grid','lost row','coherent alternate count']:
   with p.open('w') as f:csv.writer(f,lineterminator='\n').writerows(mutate(table,name))
   r=sp.run([sys.executable,'src/summarize.py']+(['--check-seal'] if 'sealed' in sys.argv else []),cwd=work,capture_output=True,text=True)
   replay=p.read_bytes()==(root/'logs/toys.csv').read_bytes()
   print(name,'summary',r.returncode,'replay equality',replay,r.stderr.strip().splitlines()[-1:] if r.returncode else '',flush=True)
   assert replay==(name=='original')
   if name=='original':assert r.returncode==0
   if 'sealed' in sys.argv and name!='original':assert r.returncode!=0
   if len(sys.argv)>1 and name not in ['original','coherent alternate count']:assert r.returncode!=0
