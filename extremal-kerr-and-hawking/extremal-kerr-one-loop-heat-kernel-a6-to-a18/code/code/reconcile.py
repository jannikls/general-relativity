"""Read the preserved evidence. Verify printed precision, Lean inventory and replay records."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
from pathlib import Path
from fractions import Fraction as Q
import hashlib, json, math, re, statistics
from decimal import Decimal
def log(name):return (Path("logs")/name).read_text()
def cert(name):return json.loads(Path("certificates/"+name+".json").read_text())
def group(fname):
    vals={k:[] for k in 'ABC'}
    for l in fname.read_text().splitlines():
        vals[l.split()[1]].append(float(l.split(' kappa ')[1].split('(')[0]))
    assert all(len(v)==12 for v in vals.values())
    return vals
def interval(x):return [min(x),max(x)]
def spread(x):return max(x)-min(x)
def check():
    c=cert('lean')
    assert c['sorry']==0 and c['theorems']==160 and 'version 4.37.1,' in c['version']
    assert c['files']=={'Laws':72,'Implications':25,'Series':63}
    assert c['axiom_counts']==dict.fromkeys(['propext','Classical.choice','Quot.sound'],118)
    names=[]
    for f,n in c['files'].items():
        src=Path('lean/'+f+'.lean').read_text()
        assert not re.search(r'\b(?:sorry|admit|unsafe|axiom|native_decide)\b',src)
        items=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(items)==n
        names+=items
    ax=log('axioms.log').splitlines()
    assert len(set(names))==len(ax)==c['theorems']
    for key,line in zip(names,ax):
        suffix=('does not depend on any axioms' if key.endswith(('_p','_q')) else
                'depends on axioms: [propext, Classical.choice, Quot.sound]')
        assert line==f"'KerrHeat.{key}' {suffix}"
    mut=cert('mutations')
    assert mut['positive_control']==0
    assert len({m['name'] for m in mut['rejections']})==len(mut['rejections'])==51
    assert all(m['exit']==1 and m['name'] in names and '.lean:6:' in m['diagnostic'] for m in mut['rejections'])
    prior=log('upstream-mutants.log').splitlines()
    assert len(prior)==35 and all(re.search(r':\d+:\d+: error: (unsolved goals|linarith failed|ring failed)',l) for l in prior)
    assert {l.split(':')[0] for l in prior}=={p.name for p in Path('data/upstream/controls/mut').glob('*.lean')}
    extra=log("extra.log").splitlines()
    assert {int(l.split(":")[1]) for l in extra}=={4,8,9,10,11,12,13}
    assert all(re.match(r"Bad[.]lean:[0-9]+:[0-9]+: error: (unsolved goals|linarith failed|Tactic .decide.)",l) for l in extra)
    assert log('spheres.log').count('True')==4 and log('fit4.log').count('True')==9
    assert 'diff*384 = -1.000000000000' in log('offset-integral.log')
    assert log('offset.log')==Path('data/archive/emp.txt').read_text()
    d=cert('density-gamma')
    note=Path("data/rounded.txt").read_text()
    table=[l for l in note.splitlines() if l.startswith('| c') and '₁' in l or l.startswith(('| c₆ ','| c₈ '))]
    assert len(table)==7
    printed=[]
    for row,(n,t) in zip(table,d.items()):
        for value,(field,(p,q)) in zip(row.split('|')[2:5],t['coefficients'].items()):
            v=value.strip().translate(str.maketrans('−⁻⁷⁶⁵⁴³²¹⁰','--76543210')).replace('×10','e')
            decimal=Decimal(v)
            e=abs(float(decimal)-(float(Q(p))/math.pi+float(Q(q))))/(10**decimal.as_tuple().exponent)
            printed.append(dict(order=n,field=field,last_place_error=e))
    assert len(printed)==21 and max(x['last_place_error'] for x in printed)<.5
    replay={}
    for k in 'sdp':
        old=group(Path('data/archive/z1_'+k+'.txt'))
        new=group(Path('logs/z1_'+k+'.txt'))
        free=[float(x.split('sa9: fitted ')[1].split('(')[0]) for x in log('free_'+k+'.txt').splitlines() if ' a8 ' in x]
        assert len(free)==6
        replay[k]=dict(free_c8=free,old=interval(new['A']),both=interval(new['C']),
             reduction=spread(new['A'])/spread(new['C']),
             reduction_selected=spread(new['A'])/spread([v for v in new['C'] if k!='p' or v>-14.27]),
             max_abs_replay_change={i:max(abs(u-v) for u,v in zip(old[i],new[i])) for i in old})
    print(replay)
    r=dict(note_roundoff=printed,archived_model_replay=replay,new_theorems=len(names),
           new_rejections=len(mut['rejections']),prior_rejections=35)
    Path('certificates/reconciliation.json').write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':check()
