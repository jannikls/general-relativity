"""Use unaltered Arb checker function at each precision in isolation with a catching main."""
import subprocess as sp,hashlib
from pathlib import Path
src=Path('code/arb.cpp').read_text().split('int main()')[0]+'''
int main(int argc,char**argv){
    string s;
    try{run(stol(argv[1]),s);cout<<s;}
    catch(const exception& e){cout<<e.what();return 9;}
}
'''
def build(S):
    Path('single.cpp').write_text(S)
    sp.run(['c++','-std=c++17','-O1','single.cpp','-lflint','-lgmp','-pthread','-o','test'],check=True)
def check(test,want):
    for bits in ('256','512'):
        p=sp.run(['./test',bits],capture_output=True,text=True)
        assert p.returncode==(0 if want=='PASS' else 9) and p.stdout.strip().endswith(want),(test,p)
        print(bits,test,'ACCEPT' if p.returncode==0 else 'REJECT',want)
a=Path('contact-minors.txt');b=Path('minor.txt')
A=Path('logs',a).read_text();B=Path('logs',b).read_text()
a.write_text(A);b.write_text(B)
build(src);check('baseline','PASS')
for title,old,new in [('even-tuned','216,125','215,125'),('odd-tuned','-9,4','-8,4'),('rotating sign','-4*sq(z)','+4*sq(z)'),('shift dropped','(2+c/y)','(2+0/y)'),('wrong growth','growth=root(2)','growth=root(3)')]:
    assert old in src
    build(src.replace(old,new,1))
    check(title,'not positive' if title=='wrong growth' else 'residual excludes zero')
build(src)
blocks=A.splitlines()
idx=1
for i in range(50):
    bad=blocks.copy();name,d,t=bad[idx].split()
    bad[idx]=f'{name} {d} 0'
    a.write_text('\n'.join(bad)+'\n')
    check('zero-det-'+name,'contact minor failed')
    idx+=1+int(d)
a.write_text(A.replace('71472968\n71472968','71472968\n71472967',1));check('wrong entry','contact minor failed')
a.write_text(A.replace('50\n','49\n',1));check('count','missing contact minors')
a.write_text(A)
b.write_text(B.replace('84990120','84990121',1));check('joint entry','det mismatch')
b.write_text('0\n'+B.split('\n',1)[1]);check('joint expected','det mismatch')
b.write_text(B.rsplit(' ',1)[0]);check('joint truncation','matrix read')
b.write_text(B)
a.write_text(A.replace('generic_8_4_0','pp_8_4_0',1));check('duplicate label','unknown, duplicate or wrong-size minor')
a.write_text(A+'0\n');check('trailing contact token','trailing contact data')
a.write_text(A)
b.write_text(B+'0\n');check('trailing joint token','trailing joint data')
print('PASS')
