"""One-factor perturbations for a disposable copy of the record."""
from pathlib import Path
import subprocess as sub, sys, re
from independent import numbers, validate
e=Path("evidence")
ref=numbers()
validate(ref)
def call(*args):
    return sub.run(args,capture_output=True,text=True)
def perturb(label,paths,tag,value,expected,extra=False,duplicate=False):
    saved={p:p.read_text() for p in paths}
    try:
        for path,raw in saved.items():
            def repl(m):
                row=tag+'\t'+value
                return row+'\n'+m[0] if duplicate else row
            changed=re.sub('^'+tag+r'\t.*$',repl,raw,flags=re.M)
            assert raw!=changed
            path.write_text(changed)
        seal=call('sha256sum','-c','--quiet','SHA256SUMS')
        assert seal.returncode==1 and 'FAILED' in seal.stdout
        check=call(sys.executable,'-B','src/check_extra.py' if extra else 'src/check.py')
        assert check.returncode in (0,1)
        if check.returncode:assert 'AssertionError' in check.stderr,check.stderr
        native='reject' if check.returncode else 'accept'
        assert native==expected,(label,native,check.stderr)
        try:validate(ref)
        except AssertionError:pass
        else:raise Exception('missed '+label)
        print('DATA',label,'seal reject','table-check',native,'independent reject')
    finally:
        for path,raw in saved.items():path.write_text(raw)
main=[e/'runA-256.tsv']
gap=[e/'gap-runB-512.tsv']
band=[e/'band-runC.tsv']
allmain=sorted(e.glob('*-[25]*.tsv'))
allmain=[i for i in allmain if 'gap-' not in i.name]
assert len(allmain)==6
perturb('sign',main,'K64_difference','[0.001 +/- 1e-53]','reject')
perturb('cost',main,'C','[0.001 +/- 1e-53]','reject')
perturb('radius',main,'S','[0.0096 +/- 0.1]','reject')
perturb('slice',main,'cap75_hi','[100 +/- 1e-53]','reject')
perturb('duplicate',main,'a','0','reject',duplicate=True)
perturb('wrong-gap',gap,'X1_B2','[1.9 +/- 1e-49]','reject',True)
perturb('dup-gap',gap,'X1_B2','[1.9 +/- 1e-49]','reject',True,True)
perturb('rho4-above-cap',band,'rho4','[1.2 +/- 1e-54]','reject',True)
perturb('rho0-negative',band,'rho0','[-0.3 +/- 1e-54]','reject',True)
perturb('B-below-segment',band,'B','[700 +/- 1e-53]','reject',True)
perturb('wrong-alpha',band,'alpha3','[31 +/- 1e-53]','reject',True)
perturb('joint-false-log',allmain,'k16_log','[12 +/- 1e-50]','reject')
perturb('joint-false-upper',allmain,'cap0_hi','[5400 +/- 1e-50]','reject')
perturb('joint-false-gap',sorted(e.glob('gap-*tsv')),'X1_B2','[1.9 +/- 1e-49]','reject',True)
# Deliberately change a primitive or an equation, leaving all tests intact.
for prog,old,new,why in [
 ('verify','24*powi(h','23*powi(h','area'),
 ('verify','/(2*y)','/(3*y)','J4'),
 ('verify','h/16);','h);','finite negative'),
 ('verify','0-b*b','b*b','impact negative'),
 ('band','v=ratio*u','v=2*ratio*u','cap E'),
 ('band','v=ratio*u','v=ratio*u+R(1)/100','P'),
 ('band','(u-v)*a','(u+v)*a','P3'),
 ('band','R(31)/160','R(30)/160','compare'),
 ('gap','-powi(1-4*u*b/9,5)','-powi(1-4*u*b/9,4)','bracket'),
 ('gap','{0,1000}','{0,1050}','compare')]:
    raw=Path('src/'+prog+'.cpp').read_text()
    assert old in raw
    Path('src/mut.cpp').write_text(raw.replace(old,new,1))
    sub.run(['g++','-std=c++17','-O1','src/mut.cpp','-lflint','-lmpfr','-lgmp','-o','mut'],check=True)
    for bits in ('256','512'):
        result=call('./mut',bits)
        if why=='compare':
            assert result.returncode==0
            name='band-runC.tsv' if prog=='band' else 'gap-runC-'+bits+'.tsv'
            assert result.stdout not in (e/name).read_text()
        else:
            assert result.returncode==1 and result.stderr.strip()=='FAIL '+why,(why,result.stderr)
    print('CPP',prog,old,'->',new,'rejected at both precisions by',why)
print('PASS 14 data challenges and 10 compiled challenges x 2')
