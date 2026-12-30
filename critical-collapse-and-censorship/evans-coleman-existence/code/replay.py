"""Self-contained check of the released files, equations, interval tests and coverage."""
from pathlib import Path
import hashlib,sys,subprocess,re
from flint import arb,ctx
if not __debug__: raise RuntimeError("Enable Python assertions")
sys.dont_write_bytecode=True
root=Path(__file__).resolve().parent
def verify():
    hashes={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
            for p in root.rglob('*') if p.is_file() and p!=root/'SHA256SUMS' and '__pycache__' not in p.parts}
    if (root/'SHA256SUMS').exists():
        expected={row[66:]:row[:64] for row in (root/'SHA256SUMS').read_text().splitlines()}
        assert hashes==expected
        print('PASS inventory',len(hashes))
    else: print('Working tree without release inventory')
verify()
import bounds
bounds.recorded(root/'evidence')
from contour import ring,rectangle,tile,B
def checks():
    folder=root/'samples'
    ctx.prec=512
    for name in ('mono','dip','odd','quad'):
        print('PASS integer ring',name,ring((folder/(name+'.ring')).read_text(),name))
    for k,target in enumerate(((2,88),(1,100))):
        assert rectangle((folder/'grid.txt').read_text(),bool(k))==target
        print('PASS integer rectangle',target)
    assert tile(folder)>B(17527)
    sets=[(folder/k).read_text().splitlines() for k in ('points','alternate256','alternate512')]
    assert all(len(rows)==2560 for rows in sets)
    for group in zip(*sets):
        rows=[tuple(map(arb,row.split(';'))) for row in group]
        assert all(len(row)==2 for row in rows)
        for col in zip(*rows):
            assert all(x.overlaps(y) for x in col for y in col)
    print('PASS constant dominance and 5120 common coordinates')
    txt=lambda name:(root/'evidence'/(name+'.txt')).read_text()
    for bits,limit in zip(('256','512'),('1.24e-24','9.23e-25')):
        for name in ('tile-full','fresh-tile'):
            for tag,bound in [('new raw radius',limit),('new outer log2','1163')]:
                assert arb(txt(name).split(tag+' '+bits+' ')[1].split(']')[0]+']')<arb(bound)
        for name,upper,gap in zip(('mono','dip','odd','quad'),('1.51e23','8.50e13','2.61e31','1.04e78'),('4.73e-33','5e-6','7e-8','25')):
            line=txt('envelopes').split('outer validation '+name+' '+bits+' ')[1].splitlines()[0]
            m,e=map(arb,line.split(' loss '))
            v=arb(txt('controls').split('validation radial '+name+' '+bits+' ')[1].splitlines()[0].split(' gap ')[1])
            assert m<arb(upper) and v-e>arb(gap)
    paths=txt('recount').splitlines()
    assert len(paths)==436
    for i,lo in enumerate((17545,15600,2732,1871)):
        sub=paths[i::4]
        assert len({line.split()[3] for line in sub})==109
        for line in sub:
            assert line.endswith(['winding 0 crossings 0','winding 0 crossings 0','winding 1 crossings 1','winding -1 crossings -1'][i])
            assert arb(line.split(' margin ')[1].split(' error ')[0])>(lo if line.split()[3]=='6077' else 0)
    print('PASS recorded radii, ring charges and path results')
checks()
for args in ('proof/check integer','proof/tail','proof/reduction','equations/tensor','equations/connection','equations/current','identities','dictionary','necessity','polar_tensor','linear_ricci','endpoints','geometry','coverage','recompute seed profile'):
    name,*flags=args.split()
    print('Checking',name,flush=True)
    msg=subprocess.check_output([sys.executable,'-Bu',name+'.py',*flags],cwd=root,text=True)
    print(msg,end='',flush=True)
    if name=='proof/check':bounds.integer(msg)
    if name=='proof/tail':assert arb(msg.split('PASS high frequencies 4107 ')[1].split(' limit ')[0])<arb('6.44')
    if name=='recompute':bounds.profile(msg)
verify()
print('PASS standalone replay')

