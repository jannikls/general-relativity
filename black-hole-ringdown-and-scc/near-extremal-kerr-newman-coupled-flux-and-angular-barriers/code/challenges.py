if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from pathlib import Path
import tempfile,sys,subprocess as sp, shutil,os
root=Path.cwd()
def run(base,label,prog='verify.py',args=(),modes=['','-O','-OO']):
    for mode in modes:
        p=sp.run([sys.executable,*([mode] if mode else []),prog,*args],cwd=base,capture_output=True,text=True,timeout=120)
        why=(p.stderr if p.returncode else p.stdout).strip().splitlines()[-1][:115]
        print(base.name,label,mode or 'plain','exit',p.returncode,why,flush=True)
        if mode:assert p.returncode==1 and 'Certificate checks require' in p.stderr
        if label=='baseline':
            if mode=='' and p.returncode:raise ValueError(p.stderr)
        elif not mode:
            assert p.returncode==1 and ('AssertionError' in why or 'reference data changed' in why),why
def mutate(base,label,paths,old,new,**kwargs):
    if isinstance(paths,str):paths=[paths]
    try:
        originals={}
        for name in paths:
            p=base/name;v=p.read_text()
            if old not in v:raise ValueError((p,old))
            originals[p]=v;p.write_text(v.replace(old,new,1))
        run(base,label,**kwargs)
    finally:
        for p,v in originals.items():p.write_text(v)
with tempfile.TemporaryDirectory(dir=root) as tmp:
    A,B=[Path(tmp)/i for i in 'AB']
    for k in (A,B):
        k.mkdir()
        src=root/('flux' if k==A else 'tower')
        for p in (src/'src').glob('*.py'):shutil.copy(p,k)
        for g in ['*.md']:
            for p in src.glob(g):shutil.copy(p,k)
        if k==A:
            for p in (src/'evidence').glob('*.log'):shutil.copy(p,k)
        else:shutil.copytree(src/'evidence',k/'evidence')
        run(k,'baseline')
    hosts=['arm','linux1','linux2']
    mutate(A,'flip-equator','arm-qr.log','-0.0444368967185','0.0444368967185')
    mutate(A,'slope-sign','coefficients.md','4.223378','-4.223378')
    mutate(A,'coefficient','coefficients.md','1019/2772','1018/2772')
    mutate(A,'mode-outlier','modes.log','1.200777711324521e-6','9999')
    mutate(A,'common-QG-corruption',[i+'-astro.log' for i in hosts],'411840447','811840447')
    mutate(A,'unbounded-direct','arm-direct.log','3.32e-48','3.32e+48')
    mutate(A,'stale-summary','qrscan.log','0.408059385384','-0.408059385384')
    mutate(A,'two-solver-bias','arm-two.log','0.0353432504609','0.035251')
    mutate(A,'forged-axioms','axioms.log','propext','sorryAx')
    mutate(B,'common-bad-loss',['evidence/'+i+'/box.log' for i in hosts],'0.141882955263596','0.941882955263596')
    mutate(B,'sign-flip','evidence/arm/full.log','-0.706324','0.706324')
    mutate(B,'bad-adjoint-budget','evidence/arm/full.log','defect allowance','defect allowance 1e99 INVALID')
    mutate(B,'bad-uncapped-QR','evidence/arm/qr.log','qr 0 3 40 10','qr 0 3 40 garbage')
    mutate(B,'forged-axioms','evidence/axioms.log','propext','sorryAx')
    mutate(B,'0.92166-fails-0.90','box.py',"'.922'","'.90'",prog='box.py',args=('256',))
    mutate(B,'0.2743-fails-0.27','box.py',"'.275'","'.27'",prog='box.py',args=('256',))
    mutate(B,'0.14188-fails-0.14','box.py',"'.1420'","'.1400'",prog='box.py',args=('256',))
    mutate(B,'bad-cone-coeff','cone.py','-59/5544','59/1',prog='cone.py',args=('256',))
    mutate(A,'bad-gauss','connection.py','-a1*a2','+a1*a2',prog='connection.py')

for k,cmd,name,old,new in [
    ('A',['mutate.py','audit'],'mutation-map.tsv','pole_endpoints','UNTESTED'),
    ('B',['challenge.py','audit'],'Negative.lean','trial_spin_cap','trial_renamed'),
    ('B',['challenge.py','audit'],'axioms.log','Quot.sound','sorryAx'),
    ('A',['mutate.py','audit'],'axioms.log','Quot.sound','sorryAx'),
    ('B',['infinity.py','256','1','3','150','100','.20'],'majorant.py','and c*F<1,','and c*F<0,'),
    ('B',['infinity.py','256','0','3','150','100','.20'],'jost.py','H>199','H>999')]:
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        d=Path(tmp)
        part=root/('flux' if k=='A' else 'tower')
        for s in [*part.joinpath('lean').glob('*.lean'),*part.joinpath('lean').glob('*.tsv'),*part.joinpath('evidence').glob('*.log')]:shutil.copy(s,d)
        for s in (part/'src').glob('*.py'):shutil.copy(s,d)
        p=d/name
        t=p.read_text()
        if old not in t:raise ValueError(old)
        p.write_text(t.replace(old,new,1))
        for flag in ['', '-O','-OO']:
            r=sp.run([sys.executable,*([flag] if flag else []),*cmd],cwd=d,capture_output=True,text=True,timeout=60)
            print(k,name,flag or 'plain','exit',r.returncode,(r.stderr or r.stdout).splitlines()[-1][:98],flush=True)
            assert r.returncode==1
            if flag:assert 'Certificate checks require' in r.stderr
            else:assert 'AssertionError' in r.stderr or 'generated source mismatch' in r.stderr
print('25 adverse cases in three modes, 75 rejections')
