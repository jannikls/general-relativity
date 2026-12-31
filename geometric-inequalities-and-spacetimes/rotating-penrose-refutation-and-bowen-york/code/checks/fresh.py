from pathlib import Path
import subprocess,tempfile,os,shutil,sys
brew=shutil.which("brew") if sys.platform=="darwin" else None
flags=[]
if brew:
    prefix=Path(brew).parent.parent
    flags=["-I"+str(prefix/"include"),"-L"+str(prefix/"lib")]
from sphere import rt,extreme
with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
    exe=temp+'/picard'
    subprocess.run(['clang++','-std=c++17','-O2',*flags,'checks/fresh.cpp','-lgmpxx','-lgmp','-o',exe],env=dict(os.environ,TMPDIR=temp,CLANG_MODULE_CACHE_PATH=temp+'/modules'),check=True)
    data=subprocess.check_output([exe],text=True)
    Path('logs/picard.dat').write_text(data)
assert len(data.splitlines())==4
for line in data.splitlines():
    name,*a=line.split()
    if name=='extreme':extreme(proposal=a)
    else:rt(name,proposal=a)
