"""Adversarial checks on evidence parsing, independent of manifest enforcement."""
from pathlib import Path
import tempfile,sys,contextlib,io
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verify_all import BASE,HOSTS,lean,numerics,need

def run():
    originals={name:(BASE/'evidence'/(name+'.log')).read_text() for name in (*HOSTS,'lean')}
    casts=[
        ('lean','Classical.choice','nonstandard','nonstandard axiom'),
        ('lean','REJECTED 20 OF 20','REJECTED 19 OF 20','live mutation'),
        ('lean','4.37.1','4.37.0','Lean build'),
        ('studio','0.34010346','0.34010347','KERR_LO'),
        ('studio','2.41558393','2.41558392','KERR_HI'),
        ('studio','0.889672746','0.889672745','AREA_ZERO'),
        ('studio','0.360195336','0.360195337','PHYSICAL_BF'),
        ('studio','0.04748079','-0.04748079','outside sign'),
        ('studio','0.16511011','-0.16511011','outside sign'),
        ('studio','35- 40+','35- 40-','signs'),
        ('studio','lower 11','lower 12','counts'),
        ('studio','1.5429803877e-65','1.5429803877e-64','temperature map'),
        ('studio','1059.6643035','1058.6643035','ratio consistency'),
        ('studio','-ftrapv','-fwrapv','compiler'),
        ('studio','RUN sanitize 512','RUN release 512','run coverage'),
        ('studio','COMPLETE','runtime error: control\nCOMPLETE','run diagnostics'),
        ('studio','CLEAN','UNCLEANED','tree or cleanup')]
    with tempfile.TemporaryDirectory() as d:
        folder=Path(d)
        for host,s in originals.items():(folder/(host+'.log')).write_text(s)
        lean(folder)
        numerics(folder)
        for host,a,b,expected in casts:
            s=originals[host]
            need(a in s,'missing control '+a)
            path=folder/(host+'.log')
            path.write_text(s.replace(a,b,1))
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    (lean if host=='lean' else numerics)(folder)
            except ValueError as exc:
                need(expected in str(exc),str(exc)+' unexpected rejection '+a)
                print('rejected',repr(a),'by',exc)
            else:
                raise ValueError('undetected change '+a)
            path.write_text(s)
    print('Rejected',len(casts),'of',len(casts),'evidence changes')
if __name__=='__main__':run()
