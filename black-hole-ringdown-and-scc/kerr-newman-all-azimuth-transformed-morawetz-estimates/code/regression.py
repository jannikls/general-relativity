"""Exercise the readers in the current Python optimization mode, on disposable data."""
from pathlib import Path
import re, subprocess, sys, tempfile
import verify as v
from numeric.forest import decode

count=0
def rejected(label,func,arg):
    global count
    try:
        func(arg)
    except (ValueError, StopIteration):
        print('Rejected',label)
        count+=1
        return
    raise RuntimeError(label)
def failed(cmd,directory,why):
    global count
    p=subprocess.run(v.python(*cmd),cwd=directory,capture_output=True,text=True)
    v.need(p.returncode and why in p.stderr,(cmd,p.stderr))
    count+=1
    print('Rejected',why)

d=Path('certificates/arm')
for name,func,pat in [('cover',v.low,'lower_down='),('certify',v.general,'margin_down '),('tails',v.tails,'margin_down=')]:
    raw=(d/(name+'.log')).read_text()
    func(raw)
    for value in ['inf','-inf','nan','0']:
        rejected(name+' '+value,func,re.sub(pat+r'\S+',pat+value,raw,count=1))
    rejected(name+' omitted row',func,re.sub(r'^.*'+pat+r'.*\n','',raw,count=1,flags=re.M))
forest=(d/'256.forest').read_bytes()
for test in [forest.replace(b'A',b'F',1),forest[:-4],forest+b'0 0 A\n']:
    rejected('cube partition',decode,test)
trial=(d/'old_trial.log').read_text()
rejected('wrong trial sign',v.trial,trial.replace('scaled_bulk [-','scaled_bulk ['))
tree=(d/'256.tree').read_bytes()
with tempfile.TemporaryDirectory() as name:
    tmp=Path(name)
    cmd=['numeric/treecheck.py',tmp.resolve()]
    failed(cmd,'.','wrong host')
    for host in ('arm','linux-a','linux-b'):
        (tmp/host).mkdir()
        for prec in (256,512):
            (tmp/host/(str(prec)+'.tree')).write_bytes(tree)
    for bad,why in [(tree.replace(b'A',b'X',1),'illegal exclusion'),(tree.replace(b'A',b'F',1),'unknown or failed node'),(tree.replace(b'1 0 0 ',b'1 0 1 ',1),'root IDs'),(tree.split(b'\n',1)[1],'expected 1152 roots')]:
        (tmp/'arm/256.tree').write_bytes(bad)
        failed(cmd,'.',why)
    # Present rows that would pass a truncated zip comparison or an empty loop.
    for row in ['', '0 '*9, '0 '*11, 'nan '+'0 '*9, 'inf '+'0 '*9]:
        file=tmp/'coeff'
        file.write_text("#!/bin/sh\nwhile read line; do echo '"+row+"'; done\n")
        file.chmod(0o700)
        failed([Path('numeric/coeff.py').resolve()],tmp,'malformed coefficient row')
    file.write_text("#!/bin/sh\ncat >/dev/null\n")
    failed([Path('numeric/coeff.py').resolve()],tmp,'coefficient row count mismatch')
v.need(count==30,count)
print('PASS',count,'reader rejection tests, optimization',sys.flags.optimize)
