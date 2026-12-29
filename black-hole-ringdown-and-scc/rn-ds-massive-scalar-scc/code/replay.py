if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Fresh personal Modal builds. No archived result, executable or target driver sent to workers."""
import personal
from inputs import contents,common,options,sha
def replay():
    personal.check()
    import modal,json
    src,headers,jobs,archives=contents()
    files={**headers,**{k+'.cpp':v for k,v in src.items()}}
    pre={k:sha(blob) for k,blob in files.items()}
    import zlib
    payload={k:zlib.compress(v) for k,v in files.items()}
    keys=list(src)
    flags,configs=common,options
    def emit(**kw):print(json.dumps(kw,sort_keys=True),flush=True)
    emit(pre=pre,common=flags,options=configs)
    app=modal.App("scalar-transmission-replay")
    image=modal.Image.from_registry("ubuntu:24.04",add_python="3.12").apt_install("g++","libflint-dev","libgmp-dev","libmpfr-dev")
    @app.cls(image=image,cpu=8,max_containers=32,memory=12288,timeout=2400,serialized=True,include_source=False,env={'OMP_NUM_THREADS':'1','MODAL_PROFILE':'personal'})
    class Clean:
        @modal.enter()
        def build(self):
            import subprocess,platform,tempfile,uuid,hashlib,concurrent.futures
            from pathlib import Path
            self.path=Path(tempfile.mkdtemp())
            self.key=uuid.uuid4().hex[:12]
            assert __debug__ and platform.machine()=='x86_64'
            self.info=[platform.machine(),subprocess.check_output(['g++','-dumpfullversion'],text=True).strip(),subprocess.check_output(['dpkg-query','-W','-f=${Version}','libflint-dev'],text=True)]
            import zlib
            for k,blob in payload.items():
                v=zlib.decompress(blob)
                dest=self.path/k
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(v)
            def compile_one(t):
                k,mode=t
                name=k+'.cpp'
                assert hashlib.sha256((self.path/name).read_bytes()).hexdigest()==pre[name]
                proc=subprocess.run(['g++',*flags,*configs[mode],name,'-o',k+mode,'-lflint','-lgmp','-lmpfr'],cwd=self.path,capture_output=True)
                if proc.returncode:raise RuntimeError(proc.stderr[-2000:])
            with concurrent.futures.ThreadPoolExecutor(6) as pool:
                list(pool.map(compile_one,[(k,m) for k in keys for m in configs]))
        @modal.method()
        def check(self,task):
            import hashlib,subprocess,time
            name,i,arg=task
            start=time.monotonic()
            def hashes():return {k:hashlib.sha256((self.path/k).read_bytes()).hexdigest() for k in payload}
            assert hashes()==pre
            outputs=[]
            for mode in configs:
                proc=subprocess.run(['./'+name+mode,*arg.split()],cwd=self.path,capture_output=True,timeout=1100)
                if proc.returncode!=0 or proc.stderr:raise RuntimeError((task,mode,proc.returncode,proc.stderr[-1600:]))
                outputs.append(proc.stdout)
            assert outputs[0]==outputs[1] and outputs[0]
            assert hashes()==pre
            return name,i,self.key,self.info,round(time.monotonic()-start,3),outputs
    tasks=[(k,i,arg) for k in ('monopole','refined','rotated','curves','barrier','angular','precision','points','evolution') for i,arg in enumerate(jobs[k])]
    got={}
    with app.run():
        emit(app=app.app_id,workers_limit=32,cpu=8)
        for k,i,key,info,dt,pair in Clean().check.map(tasks,order_outputs=False):
            assert (k,i) not in got and pair[0]==pair[1]
            got[k,i]=pair
            emit(group=k,i=i,arg=jobs[k][i],worker=key,host=info,seconds=dt,size=len(pair[0]),release=sha(pair[0]),sanitize=sha(pair[1]),remote_pre_post=pre[k+'.cpp'])
    for k,path in archives.items():
        raw=path.read_bytes()
        for j,mode in enumerate(configs):
            out=b''.join(got[k,i][j] for i in range(len(jobs[k])))
            assert out==raw,(k,mode,sha(out),sha(raw))
            emit(match=path.name,mode=mode,total=len(jobs[k]),size=len(raw),digest=sha(out))
    s,h,j,a=contents()
    post={k:sha(blob) for k,blob in {**h,**{k+'.cpp':v for k,v in s.items()}}.items()}
    assert pre==post and j==jobs
    emit(post=post,PASS=len(got))
if __name__=='__main__':replay()
