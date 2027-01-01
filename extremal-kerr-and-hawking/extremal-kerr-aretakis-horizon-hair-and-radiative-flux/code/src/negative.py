"""Run from a fresh working copy."""
from pathlib import Path
import subprocess as sp,sys,shutil,platform
from decimal import Decimal
print("trace",sys.version)
def run(argv,cwd):
    q=sp.run(argv,cwd=cwd,text=True,capture_output=True,timeout=120)
    last=(q.stderr.strip() or q.stdout.strip()).splitlines()
    if any(w in q.stderr for w in ['ModuleNotFound','SyntaxError','Permission denied','FileNotFound']):raise RuntimeError(q.stderr)
    return q.returncode,(last[-1][:95] if last else '')
def same(thing,expected):
    if thing!=expected: raise ValueError((thing,expected))
for orig in [Path('.')]:
    label='validation'
    root=Path('tests-'+label)
    root.mkdir()
    for path in [*orig.glob('*.py'),*Path('.').glob('*.txt'),*Path('.').glob('*march.log'),Path('fine-probes.log')]:
        shutil.copy(path,root/path.name)
    def mutate(name,before,after):
        body=(root/(name+'.py')).read_text()
        same(body.count(before),1)
        (root/(name+'_bad.py')).write_text(body.replace(before,after))
    mutate('exact',"eq('H5',q,-R(15,4))","eq('H5',q,-R(14,4))")
    mutate('transport','-1/(15*t**4)','-1/(16*t**4)')
    mutate('balls',"agrees('tail normalization',factor,1/(100800*pi))","agrees('tail normalization',factor,1/(100801*pi))")
    data=(root/'extension-base.txt').read_text().splitlines()
    def save(name,lines):
        (root/(name+'.txt')).write_text('\n'.join(lines)+'\n')
    def replace(name,line,col,value):
        q=data[line].split()
        q[col]=value
        a=data[:];a[line]=' '.join(q);save(name,a)
    save('short',data[:-1])
    save('twice',data+data[7:])
    save('reorder',data[:1]+data[7:]+data[1:7])
    replace('time',2,4,'104859')
    replace('nan',1,5,'nan')
    replace('shape',1,-1,'')
    replace('weight',3,3,'0.12')
    replace('degree',1,0,'32')
    replace('weak',9,7,str(Decimal(data[9].split()[7])*Decimal('0.99')))
    fake=root/'evolve'
    fake.write_text('#!/bin/sh\necho 800 1 1 1 1 1 1\n');fake.chmod(0o700)
    log=root/'base-march.log'
    oklog=log.read_text()
    cases=[
      ('symbolic_H','exact_bad.py'),
      ('kernel','transport_bad.py'),
      ('solver_short','sweep.py 32 2 256 32 1 5 0 1'),
      ('time','analyze.py time.txt'),
      ('quadrature_short','analyze.py short.txt'),
      ('extension_order','compare.py reorder.txt'),
      ('Arb_constant','balls_bad.py extension-base.txt'),
      ('Arb_weight','balls.py weight.txt'),
      ('nan_cut','analyze.py nan.txt'),
      ('malformed_cut','balls.py shape.txt'),
      ('duplicate_band','balls.py twice.txt'),
      ('wrong_degree','balls.py degree.txt'),
      ('empty_log','compare.py extension-base.txt'),
      ('wrong_digits','compare.py weak.txt'),
      ('Arb_wrong_digits','balls.py weak.txt'),
    ]
    for mode in ('','-O','-OO'):
        cmd=[sys.executable,'-B']+([mode] if mode else [])
        for prog in ['exact.py','transport.py','balls.py base2.txt fine2.txt base3.txt fine3.txt extension-fine.txt extension-base.txt','analyze.py base2.txt fine2.txt base3.txt fine3.txt','compare.py extension-fine.txt extension-base.txt']:
            status,detail=run(cmd+prog.split(),root)
            if status:raise RuntimeError((prog,mode,detail))
        print(label,mode or 'normal','5 positive runs passed',flush=True)
        for tag,prog in cases:
            if tag=='empty_log':log.write_text('')
            status,detail=run(cmd+prog.split(),root)
            if tag=='empty_log':log.write_text(oklog)
            print(label,mode or 'normal',tag,('REJECT' if status else 'ACCEPT'),status,detail,flush=True)
            same(status==0,False)
            if not any(i in detail for i in ('AssertionError','ArithmeticError','ValueError')):raise ValueError(detail)
print("PASS 45 rejected, 15 positive")
