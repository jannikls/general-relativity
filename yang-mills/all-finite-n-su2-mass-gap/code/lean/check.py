"""Generate proof controls, mutations and validate the clean builds."""
import hashlib, re
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
T = ROOT/'lean'
REV = '58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf'
def sha(b): return hashlib.sha256(b).hexdigest()
def generate():
    edits={
      'traceFill':('weight i ≤ 1','weight i ≤ 2'),
      'radialQuartic':('8*(g-a)','9*(g-a)'),
      'markedQuartic':('5*(g-u)','4*(g-u)'),
      'antisymmetric':('g+r ≤ a+b','g+r ≤ a+b+1'),
      'averageFourth':('2 * ∑ i','3 * ∑ i'),
      'colourExclusion':('overlap v = 0','overlap v = 1'),
      'trace_sqrt':('≤','≥'),'radial_split':('/√2','/√2*2'),
      'trace_bound':('((N:ℝ) - 1)','((N:ℝ) + 1)'),'psdRank':('0 ≤','0 ≥'),
      'oscillator':('a * (∑','2*a * (∑'),'wickGain':('33/500','40/500'),
      'partnerForm':('b*f ≤ e','2*b*f ≤ e'),'splitOptimal':('1/4','1/5'),
      'gammaStep':('19/25','20/25'),'ladder':('8*h^2','9*h^2'),
      'schur':('2*w','3*w'),'liftSpace':('‖r v‖^2 < δ','‖r v‖^2 < 2*δ'),
      'liftedFloor':('L ≤ e','L+1 ≤ e'),
      'sharpRadial':('182/1000','184/1000'),
      'scalarExpansion':('512000000000000','512000000000001'),
      'tensorExpansion':('512000000000000','511999999999999'),
      'gains':('0 < scalarGain','1 < scalarGain'),
      'oddIdentity':('b ≤ a','b ≤ a+1'),
      'sturmSign':('11 * remDen','10 * remDen'),'partnerSign':('≤ kCorr','≥ kCorr'),
      'partnerRemainder':('0 ≤ a *','0 ≥ a *'),'riccati':('= -5/3','= -4/3'),
      'cubeLower':('c ≤ (y-1)','c+1 ≤ (y-1)'),'inverse':('433/1000','434/1000'),
      'penalty':('171/10000','170/10000'),'evenTail':('1034/1000','1200/1000'),
      'oddTail':('1034/1000','1800/1000'),'margins':('1/60','1/10'),
      'analyticTail':('11/10','1101/1000'),'finiteTable':('1139 else 1100','1139 else 1101'),
      'finiteGap':('1100/1000','1101/1000'),'allFinite':('11/10','1101/1000')}
    extras={'traceFill':('level i ≤ last','level i ≤ last+1'),
            'averageFourth':(') / 15',') / 16'),'finiteTable':('1139 else','1140 else'),
            'evenTail':('1065/1000','1200/1000'),'margins':('0 < tensorTest','7000000000000 < tensorTest'),
            'finiteGap':('(1139:ℝ)','(1140:ℝ)'),'allFinite':('11/10','6/5'),
            'liftSpace':('δ*‖u‖^2 ≤ q u','δ/2*‖u‖^2 ≤ q u'),
            'schur':('r^2 < δ*v','r^2 ≤ δ*v'),
            'gains':('0 < tensorGain','1 < tensorGain'),
            'analyticTail':('61 ≤ n','60 ≤ n'),
            'oddTail':('1 ≤ ratio','0 ≤ ratio'),
            'sharpRadial':('1880/1000','1916/1000')}
    more={'finiteGap':('2 ≤ n','1 ≤ n'),'liftSpace':('‖r v‖^2 < δ','‖r v‖^2 ≤ δ'),
          'finiteTable':('2 ≤ i.val','1 ≤ i.val'),'sharpRadial':('1038/1000','1050/1000'),
          'evenTail':('1/60','1/50')}
    files={'lean-toolchain':(T/'lean-toolchain').read_bytes()}
    marks={}; names={}
    prefix='''import Gap
import Partner
import Quartic
open Real YM Finset
namespace Adversary
noncomputable section
set_option maxHeartbeats 3000000
set_option maxRecDepth 8000
variable {E R : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [AddCommGroup R] [Module ℝ R] [FiniteDimensional ℝ R]
'''
    bad=good=prefix
    for f in sorted(T.glob('*.lean')):
        src=f.read_text()
        assert src.startswith('import Mathlib\n') and not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|partial)\b',src)
        decls=list(re.finditer(r'^theorem (\w+) [^\n]*(?:\n [^\n]*)*',src,re.M))
        names[f.name]=[m[1] for m in decls]
        files[f.name]=f.read_bytes()
        files['Audit'+f.name]=(src+'\n'+''.join('#print axioms YM.'+n+'\n' for n in names[f.name])).encode()
        for m in decls:
            n=m[1]
            assert n in edits
            good+=m[0].replace('theorem '+n+' ','theorem original_'+n+' ')+'\n\n'
            split=re.search(r':= by|:=\n',m[0]).start()
            for i,changes in enumerate([edits,extras,more]):
                if n not in changes:continue
                a,b=changes[n]; key=n+'_'+str(i)
                claim=m[0][:split].replace(a,b,1)
                assert claim!=m[0][:split],n
                test=claim.replace('theorem '+n+' ','theorem test_'+key+' ')+m[0][split:]
                line=bad.count('\n')+1
                marks[key]=[line,line+test.count('\n'),a,b,sha(test.encode())]
                bad+=test+'\n\n'
    end='end\nend Adversary\n'
    files['Control.lean']=(good+end).encode()
    files['Negative.lean']=(bad+end).encode()
    assert len(marks)==56 and len(set(sum(names.values(),[])))==38
    return files,marks,names
def validate(r):
    files,marks,names=generate()
    assert r['inputs']=={p:sha(b) for p,b in files.items()} and marks==r['ranges']
    assert r['version'].startswith('Lean (version 4.37.1,') and r['revision']==REV
    assert set(r['logs'])==set(names)|{'Audit'+p for p in names}|{'Negative.lean','Control.lean'}
    assert r['logs']['Control.lean']==[0,''],r['logs']['Control.lean']
    for f,ns in names.items():
        assert r['logs'][f]==[0,'']
        code,out=r['logs']['Audit'+f]
        assert code==0 and len(out.splitlines())==len(ns)
        for n,s in zip(ns,out.splitlines()):
            m=re.fullmatch("'YM."+n+"' depends on axioms: \\[(.*)\\]",s)
            assert m and set(m[1].split(', '))<={'Classical.choice','Quot.sound','propext'} or s=="'YM."+n+"' does not depend on any axioms",s
    code,out=r['logs']['Negative.lean']
    assert code==1 and not re.search('timeout|unknown (identifier|constant)|unexpected token|maximum recursion|declaration uses|typeclass instance problem|panic|out of memory|heartbeat limit|interrupted|failed to synthesize|invalid field',out,re.I)
    errors=re.findall(r'^Negative.lean:(\d+):\d+: error: (.*)',out,re.M)
    assert len(errors)==out.count(': error:')
    for key,(a,b,*_) in marks.items():
        assert any(a<=int(l)<=b and re.search(r'mismatch|unsolved goals|linarith failed|mod_cast has type|Tactic .(rewrite|decide).|failed to prove|omega could not',t,re.I) for l,t in errors),key
    for l,t in errors:assert any(a<=int(l)<=b for a,b,*_ in marks.values()),(l,t)
    print('Lean 4.37.1, three separate source builds, 38 axiom lists, 56/56 clean-import mutations rejected')
