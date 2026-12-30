"""Fresh arithmetic in private temporary directories. Run with Python -B."""
import csv,re,os,sys,shutil,shlex,tempfile,subprocess
from pathlib import Path
assert __debug__
P=Path(__file__).resolve().parent
def run(job):
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        for src in [P/'numeric',P/'samples']:
            shutil.copytree(src,d,dirs_exist_ok=True)
        shutil.copyfile(P/'proof/fields',d/'fields')
        def invoke(*args):
            subprocess.run(args,cwd=d,check=True)
        def py(name,*args):invoke(sys.executable,'-Bu',name+'.py',*args)
        def build(name):
            invoke(os.getenv('CXX','c++'),'-O3','-std=c++20','-ffp-contract=off','-fno-fast-math',
                   *shlex.split(os.getenv('CPPFLAGS','')),name+'.cpp',*shlex.split(os.getenv('LDFLAGS','')),
                   '-Iinclude','-lflint','-lgmpxx','-lgmp','-lmpfr','-o',name)
        base=(d/'modes.cpp').read_text().split('int main(int argc')[0]
        if job in ('paths','allpaths'):
            build('winding')
            source=P/'inputs/Coverage'
            for r in csv.DictReader((source/'contours.csv').open()):
                i=int(r['id'])
                if job=='paths' and i!=6077:continue
                args=['./winding',str(i),r['m'],'2082' if i==6077 else r['top'],r['Im_min'],r['Im_max'],r['sampling_radius']]
                pts=d/'points' if i==6077 else source/('grids/%03d.points'%(i-6000))
                for kind,lo in zip(['normal','reverse','positive','negative'],[17545,15600,2732,1871]):
                    o=subprocess.check_output([*args,kind],cwd=d,input=pts.read_bytes()).decode()
                    if i==6077:
                        from flint import arb
                        assert arb(o.split(' margin ')[1].split(' error ')[0])>lo
                    print(o,end='')
        elif job=='seed':
            shutil.copytree(P/'seed',d,dirs_exist_ok=True)
            (d/'.build').mkdir()
            py('background')
            for k in ['fields','atlas.hpp']:assert (d/k).read_bytes()==(d/'.build'/k).read_bytes()
        elif job=='growth':
            build('growth')
            for prec in ['256','512']:invoke('./growth',prec,'full')
        elif job=='profile':
            py('validation')
        elif job=='rings':
            build('modes')
            py('envelopes')
            py('radial')
        elif job=='rectangles':
            f=d/'gate.cpp'
            f.write_text(f.read_text().replace('constexpr int n=416;', 'constexpr int n=432;'))
            (d/'solver.hpp').write_text(base)
            build('rectangles')
            py('rectangles')
        elif job=='tile':
            base=base.replace('static int n,d;', 'static Real tileK; static int n,d;').replace('arb_sub(gap.v,Real(to_string(n+1)).v,norm.v,prec);','arb_inv(gap.v,tileK.v,prec);')
            assert base.count('tileK')==2
            (d/'solver.hpp').write_text(base)
            build('substep')
            build('disk_ref')
            for bits in ['256','512']:(d/('alternate'+bits)).unlink()
            py('tile_ref','full')
            for bits in ['256','512']:
                shutil.copyfile(d/('alternate'+bits),d/'points')
                invoke('./disk_ref',bits)
        else: raise ValueError(job)
        print('PASS regenerated',job,flush=True)
if __name__=='__main__':
    for job in sys.argv[1:] or ['seed','profile','growth','rings','rectangles','tile','paths']:run(job)
