#!/usr/bin/env python3
"""Offline verification. External analytic arguments are specified in REPORT.md."""
from provenance import historical
import contextlib,io,os,re,subprocess,sys
from pathlib import Path
if not __debug__:
    raise RuntimeError('Checks require assertions. Disable -O.')
sys.dont_write_bytecode=True
os.chdir(Path(__file__).resolve().parent)
import data_bound,flanks,spin,grid,panels,derivative,wide,compact,reacting,optics,faults
from spin import Q
def check_inputs():
    # Bound to original SHA256SUMS at the time of copying. No dependency on repository layout.
    frozen={
      'spin.tsv':'3b296c8e1da683311e3f5ad93ee6a3625e34267db80cae6400e7222733ae2832',
      'grid.tsv':'de7678ee73c4462f270f14a3c5821a5d39fff865d17d8049652bc054da818249',
      'reference.tsv':'a81e1c3f7867404791e3f0a37387187dd828d92ca34805170ff9a287ef2d93dc',
      'refine.tsv':'c46d3344e8677e4d900961f878ed7b5c7a9a14d36d12750218c54cfde19778bd',
      'reference.cpp':'ba15b99c934407190176b66e8883ecb5395f483ee3f83fb31bcf6b325f98dafc',
      'grid.cpp':'642f40e861e88e5b7cdfc9781168014f6c9a3b1beaee1449baca50f9a28bf1aa',
      'spin.cpp':'33054bc96ea1eef361e8418560af3cdd0ec44f560dd7f00019d8e05669dfff4d'}
    for name,sha in frozen.items():
        assert historical(panels.digest('inputs/'+name))==sha,name
    assert Path('sample.cpp').read_text()==Path('inputs/reference.cpp').read_text().replace('J=62;', 'J=76;').replace('hi=lo+32','hi=lo+80')
    flags=Path('build.sh').read_text()
    for flag in ['-fsanitize=address,undefined','-ftrapv','-fno-sanitize-recover=all','-ffp-contract=off','-O2','-O1']:
        assert flag in flags
    assert len(panels.keys('arm'))==977
    completed={h:set(panels.keys(h)) for h in panels.LIMIT}
    assert completed['arm']==set(spin.mesh(panels.START,97))
    assert completed['arm']==completed['x86a']|completed['x86b']
    assert completed['x86a'].isdisjoint(completed['x86b'])
    assert {k for k in completed['arm'] if k[0]<15 and k[1]<91}==set(spin.mesh(panels.START[:15],91))
    environment=Path('evidence/environments.log').read_text().splitlines()
    assert len(environment)==21
    for i,host in enumerate(panels.LIMIT):
        env=environment[7*i:7*i+7]
        arm=host=='arm'
        assert env[0]==host and env[1]==('Darwin arm64' if arm else 'Linux x86_64')
        assert env[6]=='#define FLINT_VERSION "'+('3.6.0' if arm else '3.0.1')+'"'
        for phase in ('start','','flanks','faults'):
            path=Path('evidence')/phase/(host+'.log')
            assert path.with_suffix('.stderr').is_file()
            assert path.read_text().splitlines()[8]=='COMPILER '+env[2]
    assert len(list(Path('evidence').rglob('*.stderr')))==12
    assert sum(len(flanks.todo(h)) for h in panels.LIMIT)==728
    assert panels.LIMIT==dict(x86a=4,x86b=2,arm=4)
    for p in Path('evidence').rglob('*.stderr'):
        assert all(r=="tar: Ignoring unknown extended header keyword 'LIBARCHIVE.xattr.com.apple.provenance'" for r in p.read_text().splitlines()),p
    print('PASS frozen input digests, code delta, build flags and stderr')

def check_faults():
    rows=spin.audit('evidence/start/arm.log','arm','inputs/reference')
    control=next(r for r in rows if r.startswith(panels.CENTER+' 1 54 '))
    def value(r):
        return spin.parse([r],[panels.CENTER],[(1,54)])[spin.C,1,54][2]
    base=value(control)
    for host in panels.LIMIT:
        lines=spin.audit('evidence/faults/'+host+'.log',host,'sample',threads=1)
        assert len(lines)==9 and lines[-1]=='PASS 4'
        for i,(tag,_,sha) in enumerate(faults.variants()):
            assert lines[2*i]=='VARIANT '+tag+' '+historical(sha)
            v=value(lines[2*i+1])
            assert (v.hi>=base.lo and v.lo<=base.hi)==(i==0)
    print('PASS 3 unchanged panel controls, 9 disjoint mathematical mutations')
    # Demonstrate rejection independent of the manifest.
    rejected=0
    for bad in ([],[control]*2,[control.replace('e-32','e-31')],[control.replace(' 1 54 ',' 1 55 ')],
                [re.sub(r'\[\d+,\d+\]e-32','[7,6]e-32',control)]):
        try:
            spin.parse(bad,[panels.CENTER],[(1,54)])
        except (ValueError,AssertionError):
            rejected+=1
    assert rejected==5
    print('PASS 5 malformed numerical records rejected')

def logged(name,func):
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):
        func()
    assert buf.getvalue()==Path('evidence/'+name+'.log').read_text(), name
    print(buf.getvalue(),end='')

def verify():
    check_inputs()
    check_faults()
    logged('derivative',derivative.verify)
    logged('wide',wide.verify)
    s=spin.samples()
    spin.verify(s)
    m=grid.audit()
    cells=grid.chord_test(m,s)
    assert ''.join(grid.chord_rows(cells))==Path('evidence/chords.tsv').read_text()
    assert sum(b-a for _,a,b in cells)+spin.NODES[-1]-spin.NODES[0]==Q('.19')
    assert all(b<=spin.NODES[0] or a>=spin.NODES[-1] for _,a,b in cells)
    for a,v in m.items():
        assert Q('.79999')<=a-Q('1e-74')<a+Q('1e-74')<=Q('.99001')
        assert v>10**69*Q('1e-74')
    print('PASS disconnected sign intervals of radius 1e-74 at 20 grid points')
    beta=spin.ref()
    optics.verify(beta)
    logged('data',data_bound.verify)
    assert compact.beta_lo<beta.lo<beta.hi<compact.beta_hi
    logged('compact',compact.verify)
    logged('reacting',lambda:(reacting.kerr(),reacting.constants()))
    print("PASS polar numerical verification")
if __name__=="__main__":
    verify()
