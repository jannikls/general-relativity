"""Fault injection in disposable copies. Run at package root after checking SHA256SUMS."""
import sys,os,subprocess as sp,shutil,csv,tempfile,json
from pathlib import Path
from guard import reference
reference()
store=tempfile.TemporaryDirectory()
root=Path(store.name)
w=root/'trial'
def copy_inputs(dest):
    dest.mkdir()
    for sub in ('src','evidence'):shutil.copytree(sub,dest/sub)
    for f in ('replay.sh','requirements.txt'):shutil.copy(f,dest)
def cmd(f,*args):
    r=sp.run([sys.executable,*mode,'src/'+f+'.py',*args],cwd=w,capture_output=True,text=True,timeout=240)
    return r.returncode,(r.stderr or r.stdout or 'EMPTY').strip().splitlines()[-1]
def test(label,f='check',args=('evidence',),bad=True):
    global total,miss,clean
    status,msg=cmd(f,*args)
    if bad:total+=1;miss+=status==0
    else:clean+=status==0
    print(tag,mode or 'default',label,('REJECT' if status else 'ACCEPT') if bad else ('CLEAN-ERROR' if status else 'CLEAN'),status,msg[:145],flush=True)
    if status < 0 or (status == 0) == bad: raise ValueError(label)
def replace(path,a,b):
    p=w/path; data=p.read_text()
    if a not in data:raise ValueError(a)
    p.write_text(data.replace(a,b,1));return p,data
def mutate(label,path,a,b,f='check',args=('evidence',)):
    p,old=replace(path,a,b);test(label,f,args);p.write_text(old)
for tag in ['package']:
    total=miss=clean=0
    for mode in [[],['-O'],['-OO']]:
        if w.exists():shutil.rmtree(w)
        copy_inputs(w)
        test('reference','check',['evidence'],False)
        test('Arb','balls',[],False)
        test('algebra','exact',[],False)
        test('Fisher','fisher',[],False)
        for k in ['fisher.tsv','rational_fisher.tsv']:
            if (w/k).read_bytes()!=(w/'evidence'/k).read_bytes():raise ValueError(k)
        shutil.copy(w/'evidence/hist.tsv',w)
        test('diagram','figure',[],False)
        if (w/'diagnostic.svg').read_bytes()!=(w/'evidence/diagnostic.svg').read_bytes():raise ValueError('svg')
        mutate('bad-Arb','src/balls.py','if not (test)','if not (False)','balls',[])
        mutate('bad-algebra','src/exact.py','-9*e/4','-8*e/4','exact',[])
        mutate('macro-target','src/catalog.py','-32.7','-2.7')
        mutate('altered-Lean','src/Gap.lean','K x - 1','K x + 1')
        mutate('wrong-PSD','src/fisher.py','1.5e-11','1.6e-11')
        mutate('wrong-source-url','evidence/sources.tsv','arxiv.org','example.invalid')
        mutate('wrong-release-hash','evidence/sources.tsv','1473547e','3473547e')
        mutate('spin-tail','evidence/highspin.log','212 6827','112 6827')
        mutate('spin-zero','evidence/highspin.log','both 0 6827','both 1 6827')
        mutate('spin-weight','evidence/highspin.log','0.030512','0.130512')
        mutate('exact-tail','evidence/events.tsv','7732/8591','7731/8591')
        mutate('population','evidence/population.tsv','3437','3438')
        mutate('svg-wrong-label','evidence/diagnostic.svg','0 rows','9 rows')
        mutate('lean-axiom','evidence/lean.log','propext','fakeAx')
        p=w/'evidence/lean.log';p.rename(w/'missing');test('no-Lean');(w/'missing').rename(p)
        for table,col in [('slice','x95_flat_x'),('events','N'),('population','median'),('common','q05'),('rational_fisher','design_sha256'),('fisher','zJointHalf')]:
            p=w/('evidence/'+table+'.tsv');old=p.read_text();lines=old.splitlines()
            row=lines[1].split('\t');row[lines[0].split('\t').index(col)]='7777'
            lines[1]='\t'.join(row);p.write_text('\n'.join(lines)+'\n')
            test(table+'.'+col);p.write_text(old)
        p=w/'hist.tsv';data=p.read_text();p.write_text(data.replace('0','1',1));test('hist-total','figure',[]);p.write_text(data)
        rows=[r.split('\t') for r in data.splitlines()]
        row=next(r for r in rows[40:] if any(int(c)>0 for c in r))
        i=next(i for i,c in enumerate(row) if int(c)>0);row[i]=str(int(row[i])-1);row[i-1]=str(int(row[i-1])+1)
        p.write_text(''.join('\t'.join(r)+'\n' for r in rows));test('hist-moved','figure',[])
        (w/'evidence/hist.tsv').write_bytes(p.read_bytes());test('hist-moved-check')
        shutil.copy(Path('.')/'evidence/hist.tsv',w/'evidence')
        (w/'bogus').write_text('wrong');(w/'in.tsv').write_text('file\tbytes\tSHA256\tZenodo_MD5\tURL\nbogus\t5\tdeadbeef\t-\tunused\n')
        test('bad-archive','sources',['in.tsv'])
        for name in 'sources.tsv events.tsv population.tsv hist.tsv common.tsv slice.tsv catalog.log highspin.log diagnostic.svg exact.log fisher.log fisher.tsv rational_fisher.tsv'.split():shutil.copy(w/'evidence'/name,w)
        test('replay-output','check',['.'],False)
        mutate('replay-slice','slice.tsv','0.5','0.6','check',['.'])
        mutate('replay-PSD','fisher.log','1634a0','1634b0','check',['.'])
        mutate('replay-CI','common.tsv','-32.66','-33.66','check',['.'])
    print('TOTAL',tag,'negative',total,'rejected',total-miss,'misses',miss,'clean',clean,flush=True)
case=root/'faults'
copy_inputs(case)
# Only record identifiers are inspected before rejection of the invalid first payload.
for f,n in [('z3.json',7007370),('z4.json',21403342),('zspin.json',17343574)]:
    (case/f).write_text(json.dumps({'id':n}))
(case/'sim3.zip').write_bytes(b'wrong input bytes')
expected={'record':'ValueError: z3.json','archive':'ValueError: sim3.zip','missing-table':'Missing or linked file: evidence/slice.tsv','missing-proof':'Missing or linked file: evidence/lean.log','truncated-evidence':'Digest mismatch: evidence/arb-first.log','target':'Digest mismatch: src/mutants.txt'}
for flags in [[],['-O'],['-OO']]:
    for k,msg in expected.items():
        name={'record':'z3.json','archive':'sim3.zip','missing-table':'evidence/slice.tsv','missing-proof':'evidence/lean.log','truncated-evidence':'evidence/arb-first.log','target':'src/mutants.txt'}[k]
        p=case/name; old=p.read_bytes()
        if k.startswith('missing'):p.unlink()
        if k=='record':p.write_text('{"id":1}')
        if k=='truncated-evidence':p.write_bytes(old[:32])
        if k=='target':p.write_bytes(old.replace(b'= 4\n',b'= -4\n',1))
        r=sp.run([sys.executable,*flags,'src/sources.py','evidence/sources.tsv'],cwd=case,capture_output=True,text=True,timeout=10)
        p.write_bytes(old)
        if r.returncode!=1 or msg not in r.stderr:raise ValueError(k,r.returncode,r.stderr)
        print(flags or 'default',k,'REJECT',r.stderr.strip().splitlines()[-1])
print('PASS 18/18 targeted input faults')
store.cleanup()
