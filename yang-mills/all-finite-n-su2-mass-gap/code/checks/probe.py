"""Audit the scope independently, including direct dependence in the Lean environment."""
import check
src=root=check.ROOT
import re
edits={
 'liftedFloor':('Valid C L δ a b','Valid C L δ a b ∨ True'),
 'liftSpace':('0 < δ','0 ≤ δ'),
 'averageFourth':('B i j * C i j','B i j * C i j + 1'),
 'markedQuartic':('2*(a-s)','3*(a-s)'),
 'colourExclusion':('overlap u = 0','overlap u = 1'),
 'traceFill':('last * (1 +','last * (0 +'),
 'tensorExpansion':('tensorTest z','tensorTest z + 1'),
 'scalarExpansion':('scalarTest z','scalarTest z - 1'),
 'analyticTail':('11/10','1121/1000'),
 'finiteTable':('1139 else 1100','1139 else 1112'),
 'allFinite':('11/10','1112/1000'),
 'oddIdentity':('B ⊆ A','A ⊆ B')}
def files():
    base,_,ns=check.generate()
    names=sum(ns.values(),[])
    ctrl=base['Control.lean'].decode()
    bad=ctrl[:ctrl.index('theorem original_')]
    marks={}
    for t,(a,b) in edits.items():
        s=ctrl.split('theorem original_'+t+' ')[1].split('\n\n')[0]
        assert a in s.split(':=')[0]
        test='theorem challenge_'+t+' '+s.replace(a,b,1)
        marks[t]=[bad.count('\n')+1,bad.count('\n')+1+test.count('\n')]
        bad+=test+'\n\n'
    fs={'Boundary.lean':(root/'checks/Boundary.lean').read_text(),
        'Challenge.lean':bad+'end\nend Adversary\n',
        'Dependencies.lean':'import Gap\nimport Quartic\nimport Partner\nopen Lean\nrun_cmd do\n  let env ← getEnv\n  for n in ['+', '.join('``YM.'+n for n in names)+'] do\n    let some (.thmInfo info) := env.find? n | throwError "absent theorem"\n    let deps := info.value.getUsedConstants.filter fun c => `YM.isPrefixOf c\n    logInfo m!"theorem {n} uses {deps}"\n'.replace('`YM.isPrefixOf','(`YM).isPrefixOf')}
    assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|partial)\b',str(fs))
    return fs,marks,names
def validate(r):
    fs,marks,names=files()
    assert r['inputs']=={p:check.sha(b.encode()) for p,b in fs.items()}
    assert r['lean'].startswith('Lean (version 4.37.1,')
    assert r['builds']=={p:check.sha((src/'lean'/p).read_bytes()) for p in ['Gap.lean','Partner.lean','Quartic.lean']}
    code,txt=r['results']['Boundary.lean']
    assert code==0 and len(txt.splitlines())==5,txt
    for s in txt.splitlines():
        assert re.fullmatch(r"'Referee\.\w+' (?:depends on axioms: \[(?:propext|Classical.choice|Quot.sound|, )+\]|does not depend on any axioms)",s)
    code,txt=r['results']['Challenge.lean']
    assert code==1 and not re.search('timeout|unknown (identifier|constant)|unexpected token|maximum recursion|declaration uses|panic|out of memory|heartbeat limit|interrupted|failed to synthesize',txt,re.I)
    err=[int(i) for i in re.findall(r'^Challenge.lean:(\d+):\d+: error:',txt,re.M)]
    for key,(a,b) in marks.items():assert any(a<=i<=b for i in err),key
    assert len(err)==txt.count(': error:') and all(any(a<=i<=b for a,b in marks.values()) for i in err)
    code,txt=r['results']['Dependencies.lean']
    assert code==0
    dep={}
    for key,body in re.findall(r'^theorem YM\.(\w+)\b(.*?)(?=^theorem YM\.|\Z)',txt,re.M|re.S):
        dep[key]=set(re.findall(r'YM\.(\w+)\b',body)) & set(names)
    assert set(dep)==set(names),list(dep)
    hit={'allFinite'}
    while (new:=hit.union(*(dep[t] for t in hit)))!=hit: hit=new
    print('Dependencies including allFinite',len(hit),sorted(hit))
    assert len(hit)==17
    print('Five scope and table lemmas,',len(marks),'additional own-span failures')
