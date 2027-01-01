import sys, subprocess, re
from pathlib import Path
src=Path('src')
raw={n:p.read_text() for n in ('series-a','series-b','series-c') for p in (Path('evidence',n+'.log'),)}
counts=[0,0]
def run(label,file,flags,good,expected_failure,extra=()):
    p=subprocess.run([sys.executable,'-B',*flags,str(file),*extra],text=True,capture_output=True,timeout=140)
    outcome='REJECT' if p.returncode else 'ACCEPT'
    print(label,flags or 'normal',outcome,p.returncode,(p.stderr if p.returncode else p.stdout).splitlines()[-1][:130])
    if p.returncode:
        if good or expected_failure not in p.stderr or 'PASS all' in p.stdout or 'PASS 256' in p.stdout or 'PASS exact' in p.stdout: raise RuntimeError(p.stderr[:1000])
    elif not good: raise RuntimeError('escaped: '+label)
    elif not re.search(r'PASS (exact algebra|all 15 pairs|256)\s*$',p.stdout): raise RuntimeError('incomplete')
    counts[int(good)]+=1
    return p.stdout

def poison(text,old,new):
    if old not in text: raise RuntimeError(old)
    return text.replace(old,new,1)
attacks={
 'wrong_mode':lambda s:poison(s,'modes 0 1.','modes 0 7.'),
 'wide':lambda s:re.sub('modes 0 [^ ]+', 'modes 0 [1 +/- 9]',s,count=1),
 'nonfinite':lambda s:re.sub('modes 0 [^ ]+','modes 0 nan',s,count=1),
 'no_row':lambda s:re.sub(r'modes 0 .*?\n','',s,count=1),
 'no_pass':lambda s:poison(s,'PASS 256',''),
 'two_512_pass':lambda s:poison(s,'PASS 256','PASS 512'),
 'dup_pass':lambda s:poison(poison(s,'PASS 256','PASS 256\nPASS 256'),'PASS 512',''),
 'wrong_tail':lambda s:poison(s,'tail 6 0 48','tail 6 0 47'),
 'no_grid':lambda s:poison(s,'4101/4101','0/4101'),
 'wrong_bits':lambda s:poison(poison(s,'256 1','128 1'),'PASS 256','PASS 128'),
 'error_footer':lambda s:s+'Traceback (most recent call last):\n',
 'clone_host':lambda s:raw['series-c'],
 'common_tag':lambda s:s.replace('modes 0 ','modes 0.0007 '),
}
error='ValueError'
for mode in ([],['-O'],['-OO']):
        print('--------',src,mode)
        for prog,old,new,args in [('symbolic','Q(4,225)','Q(5,225)',[]),('arb_check','answers=[b**3','answers=[2*b**3',['256'])]:
            script=src/(prog+'.py')
            run('control '+prog,script,mode,True,error,args)
            mutant=Path('mutant.py')
            mutant.write_text(poison(script.read_text(),old,new))
            run('mutant '+prog,mutant,mode,False,error,args)
        for label,mod in [('control',lambda s:s),*attacks.items()]:
            for n,s in raw.items(): Path(n+'.log').write_text(mod(s) if (n=='series-a' or label=='common_tag') else s)
            good=label=='control'
            run(label,src/'compare.py',mode,good,error)
if counts!=[45,9]:raise ValueError(counts)
print('PASS 45 rejections and 9 controls')
