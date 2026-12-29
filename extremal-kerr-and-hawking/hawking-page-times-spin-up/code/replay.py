"""Fresh Linux binaries. Upload the four source files and one header only."""
import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
from pathlib import Path
import hashlib,json,zlib,modal
ROOT=Path(__file__).resolve().parent
R=ROOT
files={s:R/s for s in ('kerr_page_r2_cert.cpp','tails_kk.cpp','aggregate.cpp','replay.hpp')}
files['grproof/arb_core.hpp']=ROOT/'grproof/arb_core.hpp'
def sha(blob):return hashlib.sha256(blob).hexdigest()
app=modal.App("hawking-rates-replay")
im=modal.Image.from_registry("ubuntu:24.04",add_python="3.12").apt_install("build-essential","g++","clang","libflint-dev","libgmp-dev","libmpfr-dev")
for key,file in files.items():im=im.add_local_file(file,"/fresh/"+key,copy=True)
flags=['-O2','-O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -ftrapv']
names=['kerr_page_r2_cert','tails_kk','aggregate']
im=im.run_commands(*[f'cd /fresh && clang++ -std=c++20 -pthread -I. {args} {name}.cpp -o {name}{i} -lflint -lmpfr -lgmp' for i,args in enumerate(flags) for name in names])
@app.function(image=im,serialized=True,include_source=False,cpu=8,memory=8192,max_containers=32,timeout=3200,env={'OMP_NUM_THREADS':'1','ASAN_OPTIONS':'halt_on_error=1:detect_leaks=1','UBSAN_OPTIONS':'halt_on_error=1'})
def run(group):
    import time,subprocess,platform,os,uuid
    from concurrent.futures import ThreadPoolExecutor
    def one(spec):
        idx,name,job,inp=spec
        runs=[]
        for i in [0,1]:
            start=time.monotonic()
            p=subprocess.run(['/fresh/'+name+str(i),*job.split()],input=inp,capture_output=True,timeout=1490)
            if p.returncode or p.stderr or not p.stdout:raise RuntimeError((job,i,p.returncode,p.stderr[-2000:]))
            runs.append((p.stdout,round(time.monotonic()-start,3)))
        return idx,runs
    with ThreadPoolExecutor(max_workers=8) as pool:
        return (platform.machine(),subprocess.check_output(['dpkg-query','-W','libflint-dev','clang']).decode(),os.getenv('MODAL_TASK_ID'),list(pool.map(one,group)))
def main():
    from personal import check
    check()
    jobs=[(names[0],job) for job in (R/'jobs.txt').read_text().splitlines()]+[(names[1],str(k)) for k in range(74)]
    if len(jobs)!=780 or len(set(jobs))!=780:raise ValueError('job list')
    meta={'files':{k:sha(p.read_bytes()) for k,p in files.items()},'flags':flags,'workspace':'jannik-21093','rows':{}}

    streams={}
    def accept(record):
        arch,v,worker,items=record
        if arch!='x86_64' or '3.0.1' not in v:raise ValueError((arch,v))
        meta.update(arch=arch,version=v)
        for idx,runs in items:
            if idx in streams or runs[0][0]!=runs[1][0]:raise ValueError(idx)
            streams[idx]=runs[0][0]
            meta['rows'][idx]=[worker,*(jobs[idx] if idx<780 else ('aggregate','')),len(streams[idx]),[[sha(b),t] for b,t in runs]]
        print('accepted',len(streams),worker,flush=True)
    with modal.enable_output(),app.run():
        print('personal workspace jannik-21093',app.app_id,flush=True)
        meta['app']=app.app_id
        todo=[(i,name,job,b'') for i,(name,job) in enumerate(jobs)]
        for result in run.map([todo[i:i+8] for i in range(0,len(todo),8)],order_outputs=False):accept(result)
        panel=b''.join(streams[k] for k in range(706))
        kk=b''.join(streams[k] for k in range(706,780))
        serial=b''.join(streams[k].splitlines(keepends=True)[-1] for k in range(706))+b''.join(streams[k] for k in [778,779,*range(706,778)])
        for data,ref in [(panel,zlib.decompress((R/'panels.zlib').read_bytes())),(kk,(R/'modes.txt').read_bytes()),(serial,(R/'enclosures.txt').read_bytes())]:
            if data!=ref:raise ValueError('stream mismatch')
            print('match',len(data),sha(data),flush=True)
        accept(run.remote([(780,names[2],'',serial)]))
        if streams[780]!=(R/'certificates.txt').read_bytes():raise ValueError('aggregate')
        print('aggregate',len(streams[780]),sha(streams[780]),flush=True)
        if len(sys.argv)==2:
            with open(sys.argv[1],'x') as out: print(json.dumps(meta,sort_keys=True,indent=1),file=out)
        print('PASS 780 pairs and serial aggregate')
if __name__=='__main__':main()
