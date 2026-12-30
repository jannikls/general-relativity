"""Rebuild one or more C++ paths in private scratch space and compare exact text."""
import os,subprocess,sys,tempfile,shutil,shlex
from pathlib import Path
if not __debug__: raise RuntimeError('Assertions required')
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'crosscheck'))
sys.dont_write_bytecode=True
stages=['dim','vacuum','local','bulk','refine','dynamic','stress','flow','angular','metric','terminal','controls']
def inputs(stage):
    assert stage in stages
    if stage in stages[-4:]:
        import experiment,angular_inputs
        if stage=='metric':
            return experiment.make(),'''clang++ $flags dynamic.cpp -lflint -lgmp -o dyn
./dyn
clang++ $flags bulk.cpp -lflint -lgmp -o edge
./edge <low
./edge high <high'''
        if stage=='angular':return angular_inputs.inputs(stage)
        return getattr(angular_inputs,stage)()
    path=root/('exterior' if stage in stages[:3] else 'metric')
    files={p.name:p.read_bytes() for p in path.iterdir() if p.is_file()}
    if stage=='vacuum':files['dim.txt']=(root/'results/dim.txt').read_bytes()
    if stage=='stress':files['cut.hpp']=files['dynamic.cpp'].split(b'int main(){')[0]
    files['labels']=(root/'metric/low').read_bytes()+(root/'metric/high').read_bytes()
    run={'dim':'./run <orders','vacuum':'./run dim.txt <cases','local':'./run <cases',
         'bulk':'./run <low && ./run high <high','refine':'./run <low && ./run high <high',
         'dynamic':'./run','stress':'./run','flow':'./run <labels'}[stage]
    return files,'clang++ $flags '+stage+'.cpp -lflint -lgmp -o run\n'+run
def main():
    os.chdir(root/'crosscheck')
    for stage in sys.argv[1:] or stages:
        files,script=inputs(stage)
        with tempfile.TemporaryDirectory() as t:
            for name,data in files.items():(Path(t)/name).write_bytes(data)
            flags='-std=c++17 -O2 -ftrapv '+os.getenv('EXTRA_FLAGS','')
            cmd='set -eu\nflags='+shlex.quote(flags)+'\n'+script
            out=subprocess.check_output(['bash','-c',cmd],cwd=t,env=dict(os.environ,TMPDIR=t,OMP_NUM_THREADS='1',FLINT_NUM_THREADS='1'))
            assert out==(root/'results'/(stage+'.txt')).read_bytes(),stage
            print('MATCH',stage,flush=True)
if __name__=='__main__':main()
