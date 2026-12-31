"""Verify the extracted numeric text of the accompanying paper. See README.md."""
from collections import Counter
import ast, csv, hashlib, re, sys
from pathlib import Path
from decimal import Decimal as D, ROUND_CEILING, ROUND_HALF_EVEN
if not __debug__:
    raise RuntimeError('Assertions must be enabled')
raw = Path(sys.argv[1]).read_text(encoding='utf-8')
tokens = re.compile(r'[0-9]+(?:\.[0-9]+)*')
pages = raw.rstrip('\f\n').split('\f')
assert len(pages)==30
for n, page in enumerate(pages[1:],2):
    assert page.strip().split()[0]==str(n), (n,page[:25])
s = re.sub(r'\f\d+\n','\n',raw).replace('−','-')
body, refs = s.split('[1] M. Mars,')
# The printed publication data follow the linked entries in citation order.
meta = [
'26 193001 2009 0906.5566','59 177 2001 9911173','306 785 2011 1008.4996',
'73 185 2006 0301071','94 2003 0301073','93 081101 2004','257 29 2005 0403066',
'2022 2210.09663','2023 2308.13031','27 741 2010 0910.4785',
'15 559 2011 0905.2622','27 062001 2010 0911.0883','29 073001 2012 1111.3615',
'88 024048 2013 1306.4739','2017 1708.04646','2018 1810.11321',
'103 064025 2021 2010.15715','5 2026','5 2026']
pieces = re.split(r'\[\d+\]',refs)
assert len(pieces)==len(meta)
for i,(piece,key) in enumerate(zip(pieces,meta),1):
    assert tokens.findall(piece)==key.split(), (i,tokens.findall(piece))
assert re.findall(r'\[(\d+)\]',refs)==list(map(str,range(2,20)))

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

def text(name):
    return Path(name+'.txt').read_text()

def rounded(ref, printed, up=False):
    a,b=D(ref),D(printed)
    assert a.quantize(b,rounding=ROUND_CEILING if up else ROUND_HALF_EVEN)==b, (a,b,up)

def numbers(row):
    row=re.sub(r'\s*×\s*10-','e-',row)
    row=re.sub(r'(?<!\d)10-(\d+)','1e-\\1',row)
    return re.findall(r'-?\d+(?:\.\d+)?(?:e-\d+)?',row)

def following(start, count):
    part=body.split(start)
    assert len(part)==2, start
    return part[1].strip().splitlines()[:count]

# Continuum centers and radii at the finer resolution.
enc=text('enclosure')
data=[enc.split('m=%d panels per unit=1024 order=8 prec=256\n'%m)[1].splitlines()[:5] for m in (2,3)]
interval_rows=following('Quantity Quadrupole (m = 2) Octupole (m = 3)',4)
for line,i in zip(interval_rows,[0,1,2,4]):
    wanted=[]
    for group in data:
        wanted.extend(group[i].split('[')[1].split(']')[0].split(' +/- '))
    assert list(map(D,numbers(line)))==list(map(D,wanted)),(line,wanted)
for group,center in zip(data,['5.264e-14','5.021e-14']):
    x,r=map(D,group[4].split('[')[1].split(']')[0].split(' +/- '))
    rounded(x-r,center)
    rounded(x+r,center)
    assert abs(x-D(center))+r<D('5e-18')
shell=read('refined_linux')
weak=read('weak')
shell_rows=following('Spectral Qrot FE Qrot Scaled defect',10)
assert len(shell)==len(weak)==30
for row,r,f in zip(shell_rows,shell[2::3],weak[2::3]):
    m,e,k,q,b,res=numbers(row)
    for name,value in [('m',m),('eps',e),('a_over_eps',k)]:
        assert D(value)==D(r[name])==D(f['k' if name=='a_over_eps' else name])
    rounded(r['Q'],q)
    rounded(f['Q'],b)
    rounded(r['Ham_over_eps'],res,True)
controls={r['case']:r for x in ('controls','high','focal') for r in read(x+'_linux')[2::3]}
cfg=next(ast.literal_eval(a.value) for a in ast.parse(Path('controls.py').read_text()).body
         if isinstance(a,ast.Assign) and getattr(a.targets[0],'id',None)=='configs')
control_rows=following('Case J Input M D Qrot Defect',12)
used=set()
for line in control_rows:
    key=line[:re.search(r'\d',line).start()].replace(' ','').lower()
    used.add(key)
    r=controls[key]
    kind,j,e,d,p=cfg[key]
    values=numbers(line)
    assert D(values.pop(0))==D(r['J'])==D(str(j))
    for value in {'p':[e,p],'b':[d,p],'t':[e]}[kind]:
        assert D(values.pop(0))==D(str(value)),(line,value)
    for field in ['M','Area16','Q','Ham']:
        if field=='Q' and key=='dilation':
            assert D(r[field]).is_nan() and 'undefined' in line
        else:
            rounded(r[field],values.pop(0),field=='Ham')
    assert not values
assert used==set(controls)==set(cfg)

# Check the printed diagnostics away from the tables, including each
# decimal times a negative power of ten and its multiplicity.
for v,t in zip(shell[:3],['3.89e-7','2.08e-11','2.32e-14']):
    rounded(v['Ham_over_eps'],t,True)
for name,idx,v in [('controls',2,'1.24e-4'),('focal',0,'1.31e-6'),('focal',2,'2.02e-13')]:
    rows=[r for r in read(name+'_linux') if r['case']=='binary']
    rounded(rows[idx]['Ham'],v)
for key,t in [('binary','1.004158'),('close','1.009911'),('triaxial','1.051133')]:
    rounded(controls[key]['Q'],t)
rounded(shell[8]['Q'],'0.010526')
assert sum(D(r['Q'])<1 for r in shell[2::3])==8
for i in range(0,30,3):
    assert len({D(r['Q'])<1 for r in shell[i:i+3]+weak[i:i+3]})==1
comp=text('comparison').splitlines()
assert D(comp[0].split()[-1])<D('2.22e-14')
assert max(D(a.split()[-2]) for a in comp[5:15])<D('2.003e-5')
assert max(D(a.split()[-1]) for a in comp[5:15])<D('8.09e-10')
ind=text('independent').splitlines()
moments=[list(map(D,a.split('[')[-1].rstrip(']').split())) for a in ind if a.startswith('m ')]
assert len(moments)==4
for col,bound in zip(zip(*moments),['8.4e-17','5.2e-14','1e-17']):
    assert max(col)<D(bound)
bad=[list(map(D,a.split('[')[-1].rstrip(']').split())) for a in ind if a.startswith('drop ')]
assert len(bad)==2
for vals,target in zip(bad,['0.01956','0.02012']):
    rounded(vals[1],target)
    assert vals[2]>D('0.014')
assert re.findall(r' Q=\[\+/- (.*?)\] PASS',text('arb_linux'))==['9.33e-7','5.64e-7']
assert text('arb_linux')==text('arb_aux')==text('arb_arm')
assert '4.37.1' in text('lean') and text('lean').count('rejected ')==14
assert text('extra').count('error:')==3 and text('axioms').count('depends on axioms')==30
assert text('mutations').count('REJECT')==31 and text('tensor').count('PASS')==16
assert re.findall(r'(?:52|50)\.\d{3}\b',body)==['52.635','52.645','50.205','50.215']
for t in ('52635','52645','50205','50215'):
    assert t in Path('enclosure.cpp').read_text()
rest=body
for line in interval_rows+shell_rows+control_rows:
    assert rest.count(line)==1
    rest=rest.replace(line,'')
targets=('5.264e-14 5.021e-14 '*2+'9.33e-7 5.64e-7 8.4e-17 5.2e-14 3.89e-7 2.08e-11 '
         '2.32e-14 2.22e-14 2.003e-5 8.09e-10 1.24e-4 1.31e-6 2.02e-13').split()
pairs=re.findall(r'(\d+\.\d+)\s*×\s*10-(\d+)',rest)
assert Counter(a+'e-'+b for a,b in pairs)==Counter(targets),pairs
# Independent transcription of the analytic majorants and indices.
# Raw extraction sometimes joins an integer to its superscript.
roles={
'indices, powers, small factors and numbering':set(map(str,range(32))),
'geometry and analytic estimates':set(('32 34 35 36 37 40 43 44 45 49 50 51 52 54 60 64 65 70 80 100 120 161 '
'200 282 300 376 423 436 472 510 655 1000 1100 1101 1600 2000 3000 6000 7500 8500 8540 12000 25000 '
'30000 100000 300000 700000 6000000 0.65 0.7 0.75 1.01 1.5 1.51 2.1 2.3 6.01').split()),
'flattened powers':set('106 108 109 1010 802 60002'.split()),
'date, literature and replay counts':set('2026 72 73 1.7 1.9 1.10 1.15 1.19 1.20 1.21 2.2 33 4.37.1'.split()),
'grids, parameters and axes':set(('128 256 512 1024 2048 8192 32768 0.5 0.045 0.18 0.55 1.45 1.82 1.955 '
'0.0002 0.002 0.006 0.022 0.32 0.3 0.67 0.85').split()),
'quantities checked above':set('0.014 0.01956 0.02012 52.635 52.645 50.205 50.215 1.004158 1.009911 1.051133 0.010526'.split())|{a for a,b in pairs}
}
unmatched=Counter(tokens.findall(rest))
for label,key in roles.items():
    for value in key:
        unmatched.pop(value,None)
assert not unmatched,unmatched
allnums=tokens.findall(raw)
assert len(allnums)==sum(len(tokens.findall(page)) for page in pages)
assert len(allnums)==len(tokens.findall(rest))+sum(len(tokens.findall(line)) for line in
    interval_rows+shell_rows+control_rows)+len(tokens.findall(refs))+1+len(pages)-1
print('All 4 interval rows, 10 shell rows, 12 control rows and 19 references matched.')
print('Numeric tokens including labels, pagination, figures and references:',len(allnums))
print('Unmatched tokens:',sum(unmatched.values()))
print('Ordered numeric tokens, SHA-256 of space-separated ASCII without newline:')
print(hashlib.sha256(' '.join(allnums).encode('ascii')).hexdigest())
print('Tokens per page:',*(len(tokens.findall(p)) for p in pages))

assert hashlib.sha256(' '.join(allnums).encode('ascii')).hexdigest() == (
    '456f4b2799724481ca8e50f12b873f435ba24e189647b64a157ad55b9fd41b2a')
