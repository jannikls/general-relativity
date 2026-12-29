if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Remote negative controls in disposable translation units. Match expected rejection sites."""
from inputs import contents,common,options,sha
import personal
def experiments():
    src,headers,_,_=contents()
    a=src['angular']
    def replace(data,old,new):
        assert data.count(old)==1
        return data.replace(old,new)
    # The monopole sweep proves monotonicity on [0,.009] and never assumes a critical mass.
    # Run the implied no-real-zero test at the top of the half strip with its actual series.
    sign=b"""#define main original_main
"""+src['monopole']+b"""
#undef main
int main(int argc,char**argv){
 Precision bits(160);
 Geometry rn(0);
 A mass=A(std::stoi(argv[1]))/100000;
 A M=-rn.L*(3*rn.b+rn.d*(4*rn.b+3))/2;
 A s=(mass/M)*(mass/M);
 auto result=rn.F(J(Z(rn.k/2)),J(Z(s)),J(),680);
 auto y=result.f.re();
 std::cout<<"F="<<y.canonical(15)<<std::endl;
 if(y>0){std::cerr<<"positive F at half-index";return 1;}
 return y<0?0:2;
}
"""
    a0=src['curves']
    return headers,[
        ('mass',sign,'4867',sign,'4866','positive F at half-index'),
        ('khalf',a,'',replace(a,b'R(28)/10000',b'R(27)/10000'),'','threshold'),
        ('circle',a,'',replace(a,b'R(68)/100',b'R(69)/100'),'','circle envelope'),
        ('tube',a0,'1 204 1024 7 8 1',replace(a0,b'A rx=A(1)/16',b'x=x+A(1)/10; A rx=A(1)/16'),'1 204 1024 7 8 1','FAIL x=')]
def main():
    personal.check()
    import modal,json
    headers,tasks=experiments()
    app=modal.App("scalar-negative-controls")
    image=modal.Image.from_registry("ubuntu:24.04",add_python="3.12").apt_install("g++","libflint-dev","libgmp-dev","libmpfr-dev")
    opts,flags=options,common
    @app.function(image=image,cpu=8,max_containers=4,timeout=600,serialized=True,include_source=False,env={'OMP_NUM_THREADS':'1','MODAL_PROFILE':'personal'})
    def mutate(task):
        from pathlib import Path
        import hashlib,tempfile,subprocess
        k,normal,args,changed,args2,msg=task
        with tempfile.TemporaryDirectory() as work:
            folder=Path(work)
            for name,data in headers.items():
                dest=folder/name
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(data)
            logs=[]
            for mode,opt in opts.items():
                for index,(code,arg) in enumerate([(normal,args),(changed,args2)]):
                    f=folder/'test.cpp'
                    f.write_bytes(code)
                    before=hashlib.sha256(code).hexdigest()
                    subprocess.run(['g++',*flags,*opt,'test.cpp','-o','test','-lflint','-lgmp','-lmpfr'],cwd=work,check=True)
                    r=subprocess.run(['./test',*arg.split()],cwd=work,capture_output=True,text=True)
                    after=hashlib.sha256(f.read_bytes()).hexdigest()
                    if before!=after or r.returncode!=index or (index and msg not in r.stderr) or (not index and r.stderr):
                        raise RuntimeError((k,mode,r.returncode,r.stdout,r.stderr))
                    logs.append(dict(name=k,mode=mode,modified=index,arg=arg,pre=before,post=after,rc=r.returncode,out=r.stdout.strip(),err=r.stderr.strip()))
            return logs
    with app.run():
        print('app',app.app_id,flush=True)
        for group in mutate.map(tasks):
            for row in group:print(json.dumps(row,sort_keys=True),flush=True)
    print('PASS 4 paired negative controls in both configurations')
if __name__=='__main__':main()
