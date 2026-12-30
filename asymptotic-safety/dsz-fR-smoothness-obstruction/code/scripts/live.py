"""Compile and run the actual interval calculations. No remote services are used."""
from pathlib import Path
import tempfile, os, sys, subprocess, shlex
ROOT=Path(__file__).resolve().parents[1]
def run(sanitized=False):
    cxx=shlex.split(os.environ.get('CXX','clang++'))
    flags=['-std=c++17']+(['-O1','-g','-fsanitize=address,undefined','-fno-sanitize-recover=all','-fno-omit-frame-pointer','-ftrapv'] if sanitized else ['-O3','-DNDEBUG'])
    extra=['-I/opt/homebrew/include','-L/opt/homebrew/lib','-Wl,-rpath,/opt/homebrew/lib'] if sys.platform=='darwin' else []
    flags+=extra+shlex.split(os.environ.get('CXXFLAGS',''))
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'certificate'
        env=dict(os.environ,TMPDIR=tmp,CLANG_MODULE_CACHE_PATH=tmp+'/modules',ASAN_OPTIONS='halt_on_error=1',UBSAN_OPTIONS='halt_on_error=1')
        for folder in ('src','independent'):
            for source in sorted((ROOT/folder).glob('*.cpp')):
                cmd=cxx+flags+[str(source),'-o',str(exe),'-lflint','-lmpfr','-lgmp']
                subprocess.run(cmd,env=env,cwd=tmp,check=True)
                name=source.stem
                for bits in ('256','512'):
                    params=[['0'],['1']] if name=='map' else [['all']] if name=='audit' else [[]]
                    text=''.join(subprocess.check_output([exe,bits,*p],cwd=source.parent,text=True,env=env) for p in params)
                    if not text.endswith('verified\n'):raise ValueError(name)
                    if name=='audit':
                        from verify_all import independent
                        independent(text,int(bits))
                    elif name=='offsets':
                        from verify_all import offset
                        offset(text,int(bits))
                    elif text!=(ROOT/'records'/f'{name}-{bits}.txt').read_text():
                        raise ValueError('Different transcript for '+name+' '+bits)
                    print('PASS',folder,name,bits,flush=True)
