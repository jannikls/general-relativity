"""Recompile the four interval programs and falsify altered inputs in disposable copies."""
from pathlib import Path
import tempfile,subprocess,shutil,os,shlex,sys
if not __debug__: raise SystemExit("Use Python with assertions enabled")
root=Path(__file__).resolve().parent
def run_one(suite):
    with tempfile.TemporaryDirectory() as td:
        d=Path(td)/'test'
        shutil.copytree(root/'cert'/suite,d)
        def compile_cpp():
            args=shlex.split(os.environ.get("CXX","c++"))+['-std=c++17','-O3','-pthread']
            for key in ('CPPFLAGS','CXXFLAGS','LDFLAGS'): args+=shlex.split(os.environ.get(key,''))
            subprocess.run(args+['cert.cpp','-lflint','-lmpfr','-lgmp','-o','run'],cwd=d,check=True)
        def execute(bits=256,reject=None):
            cmd=['./run',str(bits)]
            if suite in ['coupled','poisson']:cmd.append(os.environ.get('THREADS','4'))
            out=subprocess.run(cmd,cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if reject:
                assert out.returncode==1 and reject in out.stdout.splitlines(),out.stdout[-400:]
                print(suite,reject,flush=True)
            else:
                print(suite,bits,flush=True)
                print(out.stdout,flush=True)
                assert out.returncode==0 and out.stdout.strip().endswith(('PASS','END'))
                if suite=='coupled':assert 'dual_boxes 85393 depth 24' in out.stdout
        def data(f,row,field,value,reason):
            path=d/f
            inp=path.read_text()
            lines=inp.splitlines()
            for i,line in enumerate(lines):
                if row is None or i==row:
                    tok=line.split()
                    tok[field]=value
                    lines[i]=' '.join(tok)
            path.write_text('\n'.join(lines)+'\n')
            execute(reject=reason)
            path.write_text(inp)
        def change(f,a,b,reason):
            path=d/f
            orig=path.read_text()
            assert a in orig
            path.write_text(orig.replace(a,b))
            compile_cpp()
            execute(reject='REJECT '+reason)
            path.write_text(orig)
        compile_cpp()
        for bits in (256,512):execute(bits)
        if suite=='cap':
            data('basis.txt',0,0,'2.1','FAIL cost polynomial')
            data('alphabet.txt',None,3,'1000000','FAIL Lean density inputs')
        if suite in ('poisson','coupled'):
            data('new.txt',0,4,'-1','REJECT alphabet')
            data('new.txt',1,0,'0','REJECT layers')
            change('upper.inc','/(3*c)','/(6*c)','record normalization')
            if suite=='poisson':
                change('cert.cpp','5.521055','5.30','dual/ratio')
            else:
                change('upper.inc','/(3*b)','/(6*b)','record normalization')
                change('upper.inc','goal=R("3.068")','goal=R("3.070")','dual subdivision')
                change('cert.cpp','4.654609','4.44486','dual/ratio')
                change('cert.cpp','1.00000040','1.00000039','finite transfer')
    print(suite,'complete',flush=True)
if __name__=='__main__':
    for s in sys.argv[1:] or ['baseline','cap','poisson','coupled']:run_one(s)
